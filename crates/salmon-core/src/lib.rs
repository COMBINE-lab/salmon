//! `salmon-core`: shared foundational types for the Rust port of salmon.
//!
//! This crate holds the vocabulary types used across the mapping, alignment,
//! modeling, and inference crates: library formats, mate status, log-space math
//! helpers, and the shared error type. It deliberately has no heavy
//! dependencies so every other crate can depend on it cheaply.
//!
//! # How the workspace fits together
//!
//! A salmon run is a pipeline, and each stage is its own crate:
//!
//! ```text
//!   salmon-cli      command line, argument validation
//!        │
//!   salmon-index    build/load the reference index
//!        │
//!   salmon-map      place reads on transcripts (reads mode)
//!   salmon-align    read placements out of a BAM instead (alignment mode)
//!        │
//!   salmon-model    fragment length, sequence/GC/positional bias, error model
//!   salmon-eqclass  collapse fragments into equivalence classes
//!        │
//!   salmon-infer    EM / VBEM / Gibbs — turn classes into abundances
//!        │
//!   salmon-quant    drives all of the above and writes quant.sf
//!   salmon-rad      optional compact mapping-record file format
//! ```
//!
//! Everything above depends on this crate, and this crate depends on none of
//! them: it is the shared bottom of the stack, which is why it must stay light.

pub mod atomic;
pub mod compress;
pub mod diagnostics;
pub mod error;
pub mod genemap;
pub mod libtype;
pub mod mate;
pub mod math;
pub mod progress;
pub mod quantmerge;
pub mod refprovider;
pub mod timing;

// Re-exports: the modules above are the real homes of these items, but naming
// them here lets other crates write `salmon_core::MateStatus` instead of
// `salmon_core::mate::MateStatus`. It also lets a type move between
// modules later without breaking every caller.
pub use atomic::AtomicF64;
pub use diagnostics::{
    free_disk_bytes, input_diagnostics, peak_rss_kb, Diagnostic, EmComponentsMeta, MetaFieldSource,
    MissingMetaField,
};
pub use libtype::{
    compatible_paired, compatible_single, is_compatible, observed_paired_format,
    observed_single_format, summarize_lib_format_counts, LibFormatCountsArray, LibFormatCountsFile,
    LibFormatSummary, NUM_LIB_FORMATS,
};
pub use progress::ProgressCounters;
pub use refprovider::{pack_bases, OtherRun, RefProvider, RefView};
pub use timing::PhaseTimer;

pub use error::{Result, SalmonError};
pub use libtype::{LibraryFormat, ReadOrientation, ReadStrandedness, ReadType};
pub use mate::MateStatus;

/// Current local time as an asctime-style string (`Wed Jun 10 20:34:58 2026`),
/// matching salmon's `start_time`/`end_time` format, which downstream tools parse.
pub fn asctime_now() -> String {
    jiff::ZonedDateTime::now()
        .strftime("%a %b %e %H:%M:%S %Y")
        .to_string()
}

/// The sibling path a RAD file is written to before it is finalized.
///
/// Keeping it next to the destination (rather than in a temp dir) means the
/// final rename is within one filesystem, so it is atomic; a cross-device rename
/// would degrade to a copy and reintroduce the partial-file window this exists
/// to close. The pid keeps concurrent runs targeting the same output from
/// colliding.
#[doc(hidden)]
pub fn rad_partial_path(path: &std::path::Path) -> std::path::PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(format!(".partial-{}", std::process::id()));
    path.with_file_name(name)
}

/// Names a staged write may claim, in retry order. The CLI also uses
/// this sequence to keep the destinations of concurrent sinks separate.
#[doc(hidden)]
pub fn staging_paths(preferred: &std::path::Path) -> impl Iterator<Item = std::path::PathBuf> + '_ {
    (0..=64).map(move |attempt| {
        let mut name = preferred.as_os_str().to_owned();
        if attempt != 0 {
            name.push(format!(".{attempt}"));
        }
        name.into()
    })
}

/// Open a new staging file without truncating an occupied name or following
/// a symlink. Return the actual name so the caller only publishes or removes
/// the file it created.
#[doc(hidden)]
pub fn create_staging_file(
    preferred: &std::path::Path,
) -> std::io::Result<(std::fs::File, std::path::PathBuf)> {
    open_stage(
        preferred,
        std::fs::OpenOptions::new().read(true).write(true),
    )
}

/// Internal outputs and unmapped names share the same temporary naming and
/// permission rules. Apply the limit before any data can become visible.
#[doc(hidden)]
pub fn stage_output(
    path: &std::path::Path,
) -> std::io::Result<(std::fs::File, std::path::PathBuf)> {
    let mut name = path.as_os_str().to_owned();
    name.push(format!(".tmp.{}", std::process::id()));
    let mut options = std::fs::OpenOptions::new();
    options.read(true).write(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::{OpenOptionsExt, PermissionsExt};
        match path.symlink_metadata() {
            Ok(old) if old.is_file() => {
                options.mode(old.permissions().mode() & 0o666);
            }
            Ok(_) => (),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e),
        }
    }
    open_stage(std::path::Path::new(&name), &mut options)
}

fn open_stage(
    preferred: &std::path::Path,
    options: &mut std::fs::OpenOptions,
) -> std::io::Result<(std::fs::File, std::path::PathBuf)> {
    options.create_new(true);
    let mut names = staging_paths(preferred).peekable();
    while let Some(candidate) = names.next() {
        match options.open(&candidate) {
            Ok(file) => return Ok((file, candidate)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && names.peek().is_some() => (),
            Err(e) => return Err(e),
        }
    }
    unreachable!()
}

/// Rename the finished staging file `staged` over `path`.
#[doc(hidden)]
pub fn publish_staged(staged: &std::path::Path, path: &std::path::Path) -> std::io::Result<()> {
    #[cfg(not(unix))]
    if let Ok(old) = path.symlink_metadata() {
        if old.is_file() {
            std::fs::set_permissions(staged, old.permissions())?;
        }
    }
    std::fs::rename(staged, path)
}

/// Write `path` through a temporary name and rename it into place, so a run
/// killed mid-write leaves no truncated file under the real name.
pub fn write_via_rename(
    path: &std::path::Path,
    write: impl FnOnce(&mut std::io::BufWriter<std::fs::File>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    use std::io::Write as _;
    // The temporary is created exclusively under a name of this process's
    // own (`<path>.tmp.<pid>`, then `.<pid>.<n>`), so it never truncates a
    // file it did not create (a user's `<path>.tmp`, a symlink) and a
    // temporary stranded by a killed run does not block the next one.
    let (file, tmp) = stage_output(path)?;
    let result = (|| {
        let mut w = std::io::BufWriter::new(file);
        write(&mut w)?;
        w.flush()?;
        drop(w);
        publish_staged(std::path::Path::new(&tmp), path)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    result
}

/// The output-row indices for a reference table laid out as
/// `[transcripts][decoys][shorts]`: quantified transcripts `[0, first_decoy)`,
/// the decoy block skipped, and sub-`k` "short" transcripts (reported with zero
/// counts) after it. `first_decoy_index == None` means no decoys — every
/// reference is a row.
///
/// Shared by the reads-mode writer and the RAD-requant writer so `quant.sf`
/// (and the files positionally aligned with it) contain the same row set in
/// every mode (#1140): decoys are references the index carries for mapping
/// specificity, never quantification targets.
pub fn quant_row_indices(
    total: usize,
    first_decoy_index: Option<usize>,
    num_decoys: usize,
) -> impl Iterator<Item = usize> {
    let fdi = first_decoy_index.unwrap_or(total).min(total);
    let decoy_end = match first_decoy_index {
        Some(_) if num_decoys > 0 => fdi.saturating_add(num_decoys).min(total),
        _ => total,
    };
    (0..fdi).chain(decoy_end..total)
}

/// A set of reference sequences held as one contiguous buffer plus endpoint
/// offsets, handing out `&[u8]` views.
///
/// This is the shape the data already has on disk — salmon's index stores every
/// reference concatenated into a single blob alongside an offset table — and the
/// shape [`SalmonIndex::ref_seq`](../salmon_index/struct.SalmonIndex.html) has
/// always used internally. `RefSeqs` makes it a type so callers can pass the
/// whole set around without first exploding it into `Vec<Vec<u8>>`.
///
/// Against `Vec<Vec<u8>>` for `n` references this saves `n` heap allocations and
/// `n * 24` bytes of `Vec` headers, keeps the bases contiguous rather than
/// scattered, and — where the source is already concatenated — avoids copying
/// the bases at all. On a human transcriptome (~250k references) the header
/// overhead alone is ~6 MB before a single base is stored.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RefSeqs {
    /// Every reference's bases, back to back.
    seqs: Vec<u8>,
    /// `n + 1` endpoints delimiting each reference inside `seqs`; reference `i`
    /// occupies `offsets[i]..offsets[i + 1]`.
    offsets: Vec<u64>,
}

impl RefSeqs {
    /// Wrap an already-concatenated buffer and its offset table.
    ///
    /// This is the zero-copy path: both parts are taken by value and stored as
    /// they are.
    ///
    /// # Errors
    ///
    /// Returns an error if `offsets` is empty, is not non-decreasing, or runs
    /// past the end of `seqs` — any of which would otherwise surface later as a
    /// panicking slice or, worse, as a silently wrong reference.
    pub fn from_concatenated(seqs: Vec<u8>, offsets: Vec<u64>) -> Result<Self> {
        let bad = |m: String| SalmonError::Other(m);
        if offsets.is_empty() {
            return Err(bad(
                "reference offset table is empty; expected at least one endpoint".into(),
            ));
        }
        if offsets[0] != 0 {
            return Err(bad(format!(
                "reference offset table starts at {} rather than 0",
                offsets[0]
            )));
        }
        if !offsets.windows(2).all(|w| w[0] <= w[1]) {
            return Err(bad("reference offset table is not non-decreasing".into()));
        }
        let end = *offsets.last().expect("checked non-empty") as usize;
        if end > seqs.len() {
            return Err(bad(format!(
                "reference offset table ends at {end} but the sequence buffer is only {} bytes",
                seqs.len()
            )));
        }
        Ok(Self { seqs, offsets })
    }

    /// Build from individual sequences, concatenating them.
    ///
    /// For callers that genuinely produce one sequence at a time (assembling
    /// references from an annotation, or test fixtures). Prefer
    /// [`Self::from_concatenated`] when the bytes are already contiguous.
    pub fn from_sequences<I, S>(seqs: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: AsRef<[u8]>,
    {
        let iter = seqs.into_iter();
        let (lo, _) = iter.size_hint();
        let mut buf = Vec::new();
        let mut offsets = Vec::with_capacity(lo + 1);
        offsets.push(0u64);
        for s in iter {
            buf.extend_from_slice(s.as_ref());
            offsets.push(buf.len() as u64);
        }
        Self { seqs: buf, offsets }
    }

    /// Number of references.
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Whether there are no references at all.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The bases of reference `i`, or `None` if out of range.
    pub fn get(&self, i: usize) -> Option<&[u8]> {
        let s = *self.offsets.get(i)? as usize;
        let e = *self.offsets.get(i + 1)? as usize;
        self.seqs.get(s..e)
    }

    /// Iterate every reference's bases in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[u8]> + '_ {
        (0..self.len()).map(move |i| {
            let s = self.offsets[i] as usize;
            let e = self.offsets[i + 1] as usize;
            &self.seqs[s..e]
        })
    }

    /// All references' bases, back to back.
    pub fn concatenated(&self) -> &[u8] {
        &self.seqs
    }

    /// The endpoint table; reference `i` spans `offsets[i]..offsets[i + 1]`.
    pub fn offsets(&self) -> &[u64] {
        &self.offsets
    }
}

impl std::ops::Index<usize> for RefSeqs {
    type Output = [u8];

    fn index(&self, i: usize) -> &[u8] {
        self.get(i)
            .unwrap_or_else(|| panic!("reference index {i} out of range (have {})", self.len()))
    }
}

impl<'a> IntoIterator for &'a RefSeqs {
    type Item = &'a [u8];
    type IntoIter = Box<dyn ExactSizeIterator<Item = &'a [u8]> + 'a>;

    fn into_iter(self) -> Self::IntoIter {
        Box::new(self.iter())
    }
}

#[cfg(test)]
mod publication_tests {
    use super::*;
    use std::{fs, io, io::Write};

    #[cfg(unix)]
    #[test]
    fn replacing_a_file_keeps_its_permissions() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("log");
        fs::write(&path, "old").unwrap();
        fs::set_permissions(&path, fs::Permissions::from_mode(0o600)).unwrap();
        write_via_rename(&path, |w| {
            assert_eq!(w.get_ref().metadata()?.permissions().mode() & 0o077, 0);
            w.write_all(b"new")
        })
        .unwrap();
        assert_eq!(fs::read(&path).unwrap(), b"new");
        assert_eq!(
            fs::metadata(&path).unwrap().permissions().mode() & 0o777,
            0o600
        );
        // A link is replaced; its target's mode is neither copied nor changed.
        let target = dir.path().join("target");
        fs::write(&target, "t").unwrap();
        fs::set_permissions(&target, fs::Permissions::from_mode(0o400)).unwrap();
        let link = dir.path().join("link");
        std::os::unix::fs::symlink(&target, &link).unwrap();
        write_via_rename(&link, |w| w.write_all(b"new")).unwrap();
        assert!(fs::symlink_metadata(&link).unwrap().is_file());
        assert_eq!(fs::read(&target).unwrap(), b"t");
        assert_eq!(
            fs::metadata(&target).unwrap().permissions().mode() & 0o777,
            0o400
        );
    }

    #[test]
    fn removes_only_its_own_temporary_on_failure() {
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("output");
        fs::write(&path, "old").unwrap();
        let names = |root: &std::path::Path| {
            let mut v: Vec<_> = fs::read_dir(root)
                .unwrap()
                .map(|e| e.unwrap().file_name().into_string().unwrap())
                .collect();
            v.sort();
            v
        };
        let result = write_via_rename(&path, |w| {
            w.write_all(b"partial")?;
            Err(io::Error::other("injected failure"))
        });
        assert!(result.is_err());
        assert_eq!(names(root.path()), ["output"]);
        assert_eq!(fs::read(&path).unwrap(), b"old");

        // Files it did not create are left alone and do not block the write:
        // the classic `.tmp` sibling, and a temporary stranded under this
        // process's own name (a recycled pid).
        let other = root.path().join("output.tmp");
        let stranded = root
            .path()
            .join(format!("output.tmp.{}", std::process::id()));
        fs::write(&other, "other").unwrap();
        fs::write(&stranded, "stranded").unwrap();
        write_via_rename(&path, |w| w.write_all(b"new")).unwrap();
        assert_eq!(fs::read(&path).unwrap(), b"new");
        assert_eq!(fs::read(&other).unwrap(), b"other");
        assert_eq!(fs::read(&stranded).unwrap(), b"stranded");
        assert_eq!(names(root.path()).len(), 3);
    }
}
