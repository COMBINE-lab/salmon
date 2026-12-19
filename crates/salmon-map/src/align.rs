//! Alignment validation of mapping candidates.
//!
//! # Why candidates are verified
//!
//! Chaining says a read *could* align here; it does not say how well. Transcripts
//! sharing a repeat, a domain or a low-complexity stretch produce plausible
//! chains for reads that did not come from them. Alignment settles it by lining
//! the read's bases up against the reference and scoring the result: matches earn
//! points, mismatches and gaps cost them.
//!
//! A candidate is kept only if it scores close enough to a perfect alignment,
//! which is what makes salmon's mapping *selective* — sensitive enough to keep
//! genuine multi-mappings, strict enough to reject coincidental ones.
//!
//! # Affine gaps, briefly
//!
//! A gap of length `n` costs `gapo + gape * n`, not `n` times a flat penalty.
//! The one-off opening cost makes a single long gap much cheaper than several
//! short ones, which matches how insertions and deletions actually occur.
//!
//! Salmon's selective alignment doesn't trust a MEM chain on its own — it
//! validates each candidate by aligning the read against the reference window
//! the chain implies, and keeps the candidate only if the alignment score
//! clears `minScoreFraction * perfectScore`. This mirrors salmon's
//! `PuffAligner::calculateAlignments`, scored with [`ksw2rs`] (a Rust port of
//! `ksw_extz2_sse` with runtime-dispatched SIMD kernels), matching C++ salmon's
//! banded scoring.
//!
//! The wrapper takes the reference sequence bytes as input so it has no
//! dependency on where those bytes are stored; the full mapper supplies them.
//!
//! ## Scoring
//! salmon's affine scoring is given as positive magnitudes (`--ma/--mp/--go/--ge`);
//! ksw2 charges `gapo + gape * len` per gap, which we pass through directly.

use crate::chain::MemChain;
use salmon_core::RefView;

/// Affine-gap scoring and validation thresholds (salmon `--ma/--mp/--go/--ge`,
/// `--minScoreFraction`). Penalties are positive magnitudes.
#[derive(Debug, Clone)]
pub struct AlignConfig {
    pub match_score: i8,
    pub mismatch_pen: i8,
    pub gap_open_pen: i8,
    pub gap_extend_pen: i8,
    /// minimum score as a fraction of the perfect score for a valid alignment
    pub min_score_fraction: f32,
    /// extra reference bases beyond the read length to include in the window,
    /// giving the aligner room for net deletions in the read
    pub indel_margin: usize,
    /// ksw2 DP bandwidth (salmon's `dpBandwidth`)
    pub bandwidth: i32,
    /// score the full read with one DP (`true`) vs. PuffAligner-style scoring
    /// of only the inter-MEM gaps and flanks, treating MEMs as exact matches
    /// (`false`, salmon's default = faster). Salmon's `--fullLengthAlignment`.
    pub full_length_alignment: bool,
    /// allow soft-clipping read ends in flank extension (salmon's `--softclip`):
    /// a read flank takes `max(mqe, mte, -softclip_penalty)` instead of
    /// requiring full consumption (`mqe`). Implies [`Self::softclip_overhangs`].
    pub softclip: bool,
    /// allow soft-clipping only read bases that overhang a transcript end
    /// (salmon's `--softclipOverhangs`): a read flank takes `max(mqe, mte)`.
    pub softclip_overhangs: bool,
    /// what `--softclip` charges for clipping a read flank where the reference
    /// continues (bases past a transcript end are always clipped free). Without
    /// it a flank's mismatches near a read end cost nothing, and reads pick up
    /// near-tied extra targets wherever isoforms diverge close to a read end.
    pub softclip_penalty: u16,
}

/// Default [`AlignConfig::softclip_penalty`] (`--softclipPenalty`): five
/// matches' worth at the default match score, close to BWA-MEM's clip penalty.
pub const DEFAULT_SOFTCLIP_PENALTY: u16 = 10;

impl AlignConfig {
    /// The lowest score `--softclip` gives a read flank: clipping it outright.
    #[inline]
    fn clip_floor(&self) -> i32 {
        -i32::from(self.softclip_penalty)
    }
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_pen: 4,
            gap_open_pen: 6,
            gap_extend_pen: 2,
            min_score_fraction: 0.65,
            indel_margin: 32,
            bandwidth: 15,
            // anchored (inter-MEM-gap) scoring by default, matching salmon.
            full_length_alignment: false,
            softclip: false,
            softclip_overhangs: false,
            softclip_penalty: DEFAULT_SOFTCLIP_PENALTY,
        }
    }
}

/// Result of validating a mapping candidate by alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Alignment {
    /// optimal alignment score over the window
    pub score: i32,
    /// whether `score >= min_score_fraction * perfect_score`
    pub valid: bool,
}

/// Reverse-complement a DNA base (ACGT, case-insensitive; anything else → N).
#[inline]
fn comp(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Reverse-complement a DNA byte slice (ACGT, case-insensitive output upper).
pub(crate) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| comp(b)).collect()
}

/// Reverse-complement `s` into `out` (cleared first), reusing its allocation.
#[inline]
pub(crate) fn revcomp_into(s: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(s.iter().rev().map(|&b| comp(b)));
}

/// The perfect (all-match) score for a read of length `read_len`.
#[inline]
pub fn perfect_score(read_len: usize, cfg: &AlignConfig) -> i32 {
    read_len as i32 * cfg.match_score as i32
}

/// Minimum alignment score for a read of `read_len` to be accepted, matching
/// salmon/pufferfish's `minAcceptedScore = floor(minScoreFraction · matchScore ·
/// readLen)` with acceptance `score > minAcceptedScore` (strict). Using `floor`
/// with strict `>` (rather than `score (f32) >= frac·perfect`) avoids an
/// off-by-one at read lengths where `frac·matchScore·len` is an integer.
#[inline]
pub fn min_accepted_score(read_len: usize, cfg: &AlignConfig) -> i32 {
    (cfg.min_score_fraction as f64 * cfg.match_score as f64 * read_len as f64).floor() as i32
}

/// Validate a mapping candidate by banded alignment of the read against the
/// reference window implied by the chain.
///
/// `ref_seq` is the full forward sequence of the candidate's reference.
/// `chain.is_fw` selects whether the read or its reverse complement is the
/// query (the chain is always expressed in the reference-forward frame).
/// Returns `None` if a usable window cannot be formed (e.g. read shorter than
/// nothing, or the window is empty).
///
/// The score of an alignment that is not `valid` is only an upper bound: flanks
/// stop as soon as the read cannot be accepted. [`align_chain_exact`] gives the
/// score regardless.
pub fn align_chain(
    read: &[u8],
    ref_seq: &[u8],
    chain: &MemChain,
    cfg: &AlignConfig,
) -> Option<Alignment> {
    align_chain_view(read, RefView::Bytes(ref_seq), chain, cfg)
}

/// [`align_chain`], reading the reference through a view.
pub fn align_chain_view(
    read: &[u8],
    ref_seq: RefView<'_>,
    chain: &MemChain,
    cfg: &AlignConfig,
) -> Option<Alignment> {
    align_chain_clipped_view(read, ref_seq, chain, cfg, (0, 0))
}

/// [`align_chain_view`] scoring only the query (the read, or its reverse
/// complement for a reverse-strand chain, in reference-forward order) with
/// `clip.0` bases removed from its left end and `clip.1` from its right.
///
/// The clipped bases are adapter read-through of a dovetailed pair: they lie
/// past the other mate's 5' end, outside the fragment. They contribute nothing
/// to the score, as a soft clip does under `--softclip`, and the acceptance
/// threshold is `minScoreFraction` of a perfect alignment of the kept bases,
/// since those are all the insert the read holds. MEMs reaching into a clipped
/// end are cut back to the kept bases. With no clip this is
/// [`align_chain_view`].
pub fn align_chain_clipped_view(
    read: &[u8],
    ref_seq: RefView<'_>,
    chain: &MemChain,
    cfg: &AlignConfig,
    clip: (i32, i32),
) -> Option<Alignment> {
    let kept = read.len() as i32 - clip.0.max(0) - clip.1.max(0);
    if kept <= 0 {
        return None;
    }
    align_chain_above(
        read,
        ref_seq,
        chain,
        cfg,
        min_accepted_score(kept as usize, cfg),
        clip,
    )
}

/// [`align_chain`], with the exact score even when the alignment is not valid.
pub fn align_chain_exact(
    read: &[u8],
    ref_seq: RefView<'_>,
    chain: &MemChain,
    cfg: &AlignConfig,
) -> Option<Alignment> {
    align_chain_above(read, ref_seq, chain, cfg, NO_FLOOR, (0, 0))
}

/// `mems` cut to the query interval `[lo, hi)` and shifted so `lo` is offset 0;
/// anchors wholly outside it are dropped.
fn clip_mems(mems: &[crate::mem::Mem], lo: i32, hi: i32) -> Vec<crate::mem::Mem> {
    mems.iter()
        .filter_map(|m| {
            let s = m.read_start.max(lo);
            let e = m.read_end().min(hi);
            (e > s).then(|| crate::mem::Mem {
                read_start: s - lo,
                ref_start: m.ref_start + (s - m.read_start),
                len: e - s,
            })
        })
        .collect()
}

fn align_chain_above(
    read: &[u8],
    ref_seq: RefView<'_>,
    chain: &MemChain,
    cfg: &AlignConfig,
    floor: i32,
    clip: (i32, i32),
) -> Option<Alignment> {
    if read.is_empty() || ref_seq.is_empty() {
        return None;
    }
    let (clip_l, clip_r) = (clip.0.max(0), clip.1.max(0));

    // The kept query starts `clip_l` bases right of the read's projected start.
    let diag_origin = chain.ref_start() - chain.read_start() + clip_l;
    let win_start = diag_origin.max(0);
    let reflen_i = ref_seq.len() as i32;

    // `align_chain` runs once per candidate (millions of times), usually many
    // times per read, so a read's reverse complement is kept between calls.
    ALIGN_QUERY.with(|memo| {
        let mut memo = memo.borrow_mut();
        let full: &[u8] = if chain.is_fw {
            read
        } else {
            memo.revcomp_of(read)
        };
        let full_len = full.len() as i32;
        if clip_l + clip_r >= full_len {
            return None;
        }

        // Invariant boundary: every MEM must lie within the read and the reference.
        // Seeding guarantees this; a violation is an upstream bug. We `debug_assert`
        // so it surfaces loudly in tests/dev (rather than being silently masked —
        // this is how issue #1038, a contig-overshoot in piscem-rs's skip search,
        // was found), and degrade to "skip candidate" in release so a future
        // coordinate bug can never turn into an out-of-bounds slice panic.
        let out_of_bounds = chain.mems.iter().any(|m| {
            m.read_start < 0
                || m.ref_start < 0
                || m.len <= 0
                || m.read_end() > full_len
                || m.ref_end() > reflen_i
        });
        debug_assert!(
            !out_of_bounds,
            "align_chain: chain MEM outside read/reference bounds (qlen={full_len} reflen={reflen_i}) — upstream seeding bug"
        );
        if out_of_bounds {
            return None;
        }
        // Score only the kept bases (all of them unless a dovetail clips some).
        let query = &full[clip_l as usize..(full_len - clip_r) as usize];
        let qlen = query.len() as i32;
        let clipped_mems;
        let mems: &[crate::mem::Mem] = if clip_l == 0 && clip_r == 0 {
            &chain.mems
        } else {
            clipped_mems = clip_mems(&chain.mems, clip_l, full_len - clip_r);
            &clipped_mems
        };

        let score = if cfg.full_length_alignment {
            // Full-read DP over the implied window.
            let win_end = (win_start + qlen + cfg.indel_margin as i32).min(ref_seq.len() as i32);
            if win_end <= win_start {
                return None;
            }
            REF_WINDOW.with(|buf| {
                let buf = &mut buf.borrow_mut();
                let rwin = ref_seq.slice(win_start as usize, win_end as usize, buf);
                ksw2_align_score(query, rwin, cfg)
            })
        } else {
            // PuffAligner-style: exact-MEM segments + DP of inter-MEM gaps/flanks.
            anchored_score_above(query, ref_seq, mems, cfg, floor)
        };

        let valid = score > min_accepted_score(query.len(), cfg);

        Some(Alignment { score, valid })
    })
}

thread_local! {
    /// Per-thread cache of gap/flank DP scores, keyed by the exact (kind, query,
    /// ref) triple — salmon's alignment cache, to avoid re-running identical DPs
    /// (common for shared gaps/flanks across the candidate placements of one
    /// read). salmon scopes this cache per read; we instead bound it by size
    /// (see [`GAP_CACHE_CAP`]) so it cannot grow without limit over a whole run
    /// — an unbounded thread-local here cost tens of GB on a 36M-read library.
    static GAP_CACHE: std::cell::RefCell<GapCache> =
        std::cell::RefCell::new(GapCache::default());
    /// Per-thread ksw2 scratch. This reuses both the ksw DP workspace/result and
    /// the DNA5-encoded query/target buffers between small gap/flank DPs.
    static KSW_SCRATCH: std::cell::RefCell<KswScratch> =
        std::cell::RefCell::new(KswScratch::default());
    /// Per-thread buffer for the reference bytes of one gap or flank.
    static REF_WINDOW: std::cell::RefCell<Vec<u8>> =
        const { std::cell::RefCell::new(Vec::new()) };
    /// Per-thread reverse complements for [`align_chain`].
    static ALIGN_QUERY: std::cell::RefCell<RevcompMemo> =
        std::cell::RefCell::new(RevcompMemo::default());
}

/// The reverse complements of the last two reads seen: a pair's candidates
/// alternate between its mates, and comparing a read is far cheaper than
/// complementing it.
#[derive(Default)]
struct RevcompMemo {
    /// `(read, its reverse complement)`
    slots: [(Vec<u8>, Vec<u8>); 2],
    /// the slot to replace next
    next: usize,
}

impl RevcompMemo {
    #[inline]
    fn revcomp_of(&mut self, read: &[u8]) -> &[u8] {
        let i = match self.slots.iter().position(|(src, _)| src == read) {
            Some(i) => i,
            None => {
                let i = self.next;
                self.next = 1 - i;
                let (src, rc) = &mut self.slots[i];
                src.clear();
                src.extend_from_slice(read);
                revcomp_into(read, rc);
                i
            }
        };
        &self.slots[i].1
    }
}

struct KswScratch {
    aligner: ksw2rs::Aligner,
    query: Vec<u8>,
    target: Vec<u8>,
}

impl Default for KswScratch {
    fn default() -> Self {
        Self {
            aligner: ksw2rs::Aligner::new(),
            query: Vec::new(),
            target: Vec::new(),
        }
    }
}

/// Maximum number of cached (kind, query, ref) DP scores per thread. The cache
/// dedups identical inter-MEM gap / flank alignments, both across one read's
/// candidate targets and across reads. When the cap is hit we clear the whole
/// cache, keeping peak memory at a few MB per thread instead of unbounded growth.
///
/// Measured hit rates on 10M paired reads against a GRCh38 cDNA index:
///
/// | cache | probes      | hits       | hit rate |
/// |-------|-------------|------------|----------|
/// | gap   |   5,044,438 |  4,550,348 |    90.2% |
/// | flank | 113,786,498 | 57,614,418 |    50.6% |
///
/// An earlier version of this comment claimed "cross-read reuse is rare (flanks
/// are read-specific)" and on that basis the flank cache looked close to
/// useless. It is not: it avoids ~57.6M DP calls per run, and flank probes
/// outnumber gap probes 22:1, so the flank path is where both the saved work and
/// the allocator traffic actually are.
///
/// Note these caches are on the default (anchored) scoring path only.
/// `--fullLengthAlignment` takes the whole-read `ksw2_align_score` branch and
/// never reaches them (measured: zero probes).
const GAP_CACHE_CAP: usize = 32_768;

/// Which DP a cache entry holds. Gap and flank scores come from *different*
/// functions (`ksw2_gap_global` vs `ksw2_flank_extend`) over the same kind of
/// byte pair, so the discriminant is part of the key. It used to be smuggled in
/// as a trailing `0`/`1` byte appended to the query, which worked only because
/// no ACGT base equals `0x00` or `0x01` — an unasserted assumption about read
/// content guarding a silently-wrong-score failure mode.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
enum GapKind {
    /// inter-MEM gap, both substrings fully consumed
    Gap = 0,
    /// read flank anchored on its left (3' flank)
    FlankLeftAnchored = 1,
    /// read flank anchored on its right (5' flank)
    FlankRightAnchored = 2,
    /// the same two flanks, holding a score their true score is known to be under
    FlankLeftBelow = 3,
    FlankRightBelow = 4,
    /// the two flanks again, scored with a soft-clip mode's `mte` in play (see
    /// [`clip_is_moot`]); kept apart from the clip-free entries, whose keys are
    /// trimmed targets that a soft-clip score of the same bytes would not match
    FlankLeftClip = 5,
    FlankRightClip = 6,
    FlankLeftClipBelow = 7,
    FlankRightClipBelow = 8,
}

/// One cached DP score. `seqs` holds the query bytes followed by the target
/// bytes in a single allocation (rather than two `Box<[u8]>`), so a miss costs
/// one allocation instead of two.
struct GapEntry {
    kind: GapKind,
    seqs: Box<[u8]>,
    qlen: u32,
    score: i32,
}

/// Per-thread exact memo table for gap/flank DP scores.
///
/// Uses `hashbrown::HashTable` rather than a `HashMap` so a lookup can probe
/// with the *borrowed* `(kind, query, target)` triple. A `HashMap` keyed by owned
/// bytes forces the caller to materialize the key before it can ask whether the
/// entry exists, which meant two heap allocations and two frees on **every**
/// probe, cache hits included — pure overhead on the hottest inner loop in the
/// mapper. Only a miss allocates now, and only once.
///
/// The comparison is still byte-exact, so a hit always returns the score that
/// the DP would have produced. (A digest-only key would have been cheaper still,
/// but it trades exactness for a collision probability, and a wrong alignment
/// score is not a trade worth making here.)
struct GapCache {
    table: hashbrown::HashTable<GapEntry>,
    hasher: ahash::RandomState,
}

impl Default for GapCache {
    fn default() -> Self {
        Self {
            table: hashbrown::HashTable::new(),
            // Fixed seeds: the lookup is byte-exact so the seed cannot affect
            // results, but pinning it keeps bucket layout (and therefore
            // profiling runs) reproducible.
            hasher: ahash::RandomState::with_seeds(
                0x51_7c_c1_b7,
                0x27_22_0a_95,
                0x9e_37_79_b9,
                0x85_eb_ca_6b,
            ),
        }
    }
}

/// Hash a borrowed cache key. Must stay in lockstep with [`GapCache::eq`].
///
/// A free function rather than a method so the rehash-on-growth closure can call
/// it while the table itself is mutably borrowed.
#[inline]
fn gap_hash(hasher: &ahash::RandomState, kind: GapKind, q: &[u8], t: &[u8]) -> u64 {
    use std::hash::{BuildHasher, Hash, Hasher};
    let mut h = hasher.build_hasher();
    (kind as u8).hash(&mut h);
    q.hash(&mut h);
    t.hash(&mut h);
    h.finish()
}

impl GapCache {
    /// Exact equality between a stored entry and a borrowed key.
    #[inline]
    fn eq(e: &GapEntry, kind: GapKind, q: &[u8], t: &[u8]) -> bool {
        e.kind == kind
            && e.qlen as usize == q.len()
            && e.seqs.len() == q.len() + t.len()
            && &e.seqs[..q.len()] == q
            && &e.seqs[q.len()..] == t
    }

    /// Cached score for this key, if present. Allocates nothing.
    #[inline]
    fn get(&self, kind: GapKind, q: &[u8], t: &[u8]) -> Option<i32> {
        let h = gap_hash(&self.hasher, kind, q, t);
        self.table
            .find(h, |e| Self::eq(e, kind, q, t))
            .map(|e| e.score)
    }

    /// Lower the bound held for this key, or record it.
    fn lower(&mut self, kind: GapKind, q: &[u8], t: &[u8], bound: i32) {
        let h = gap_hash(&self.hasher, kind, q, t);
        if let Some(e) = self.table.find_mut(h, |e| Self::eq(e, kind, q, t)) {
            e.score = e.score.min(bound);
        } else {
            self.insert(kind, q, t, bound);
        }
    }

    /// Record a score, clearing the whole table first if it has reached the cap.
    fn insert(&mut self, kind: GapKind, q: &[u8], t: &[u8], score: i32) {
        let GapCache { table, hasher } = self;
        if table.len() >= GAP_CACHE_CAP {
            table.clear();
        }
        let h = gap_hash(hasher, kind, q, t);
        let mut seqs = Vec::with_capacity(q.len() + t.len());
        seqs.extend_from_slice(q);
        seqs.extend_from_slice(t);
        let entry = GapEntry {
            kind,
            seqs: seqs.into_boxed_slice(),
            qlen: q.len() as u32,
            score,
        };
        // The hash is a pure function of the entry's own key, so rehashing on
        // growth just recomputes it.
        table.insert_unique(h, entry, |e| {
            let (q, t) = e.seqs.split_at(e.qlen as usize);
            gap_hash(hasher, e.kind, q, t)
        });
    }
}

/// PuffAligner-style score: each MEM contributes an exact-match score and only
/// the inter-MEM gaps and the read flanks are DP-aligned (with ksw2), reusing
/// cached results for repeated substrings. Treating MEMs as fixed exact matches
/// is what makes this cheaper than a full-read DP; it can be marginally lower
/// than the global optimum when re-aligning across a MEM boundary would help.
#[cfg(test)]
fn anchored_align_score(
    query: &[u8],
    ref_seq: &[u8],
    mems: &[crate::mem::Mem],
    cfg: &AlignConfig,
) -> i32 {
    anchored_score_above(query, RefView::Bytes(ref_seq), mems, cfg, NO_FLOOR)
}

/// A floor no score reaches down to, for when every score matters.
const NO_FLOOR: i32 = i32::MIN / 2;

/// [`anchored_align_score`] for a caller that only tells apart scores above
/// `floor`: the score if it is above, otherwise `floor` or less. The flanks run
/// last, knowing what they must reach, since they take most of the DP.
fn anchored_score_above(
    query: &[u8],
    ref_seq: RefView<'_>,
    mems: &[crate::mem::Mem],
    cfg: &AlignConfig,
    floor: i32,
) -> i32 {
    if mems.is_empty() {
        return i32::MIN / 4;
    }
    let mut buf = REF_WINDOW.with(|b| std::mem::take(&mut *b.borrow_mut()));
    let score = anchored_score_in(query, ref_seq, mems, cfg, floor, &mut buf);
    REF_WINDOW.with(|b| *b.borrow_mut() = buf);
    score
}

fn anchored_score_in(
    query: &[u8],
    ref_seq: RefView<'_>,
    mems: &[crate::mem::Mem],
    cfg: &AlignConfig,
    floor: i32,
    buf: &mut Vec<u8>,
) -> i32 {
    let qlen = query.len() as i32;
    let reflen = ref_seq.len() as i32;
    let m = cfg.match_score as i32;
    let mut score = 0i32;

    // MEM exact-match segments + inter-MEM gaps.
    for (i, mem) in mems.iter().enumerate() {
        score += mem.len * m;
        if i + 1 < mems.len() {
            let nxt = &mems[i + 1];
            // Per-axis overlap of this MEM with the next (negative ⇒ a true gap).
            let read_ov = mem.read_end() - nxt.read_start;
            let ref_ov = mem.ref_end() - nxt.ref_start;
            // Trim the overlapping exact bases back to a common boundary on BOTH
            // axes, then DP-align whatever residual remains between the MEMs:
            //  * same diagonal (read_ov == ref_ov): residual is empty on both
            //    axes, so this degenerates to "remove the double-counted bases"
            //    (the cached gap DP returns 0 for empty/empty);
            //  * gap-separated (both overlaps <= 0): ov is 0 and we DP the gap;
            //  * different diagonals (read_ov != ref_ov): trimming to the larger
            //    overlap exposes the implied indel as a one-sided residual, which
            //    the gap DP penalizes — instead of the indel being silently
            //    absorbed as a plain overlap (which inflated the score).
            let ov = read_ov.max(ref_ov).max(0);
            score -= ov * m;
            let q_lo = (mem.read_end() - ov)
                .max(mem.read_start)
                .min(nxt.read_start) as usize;
            let t_lo = (mem.ref_end() - ov).max(mem.ref_start).min(nxt.ref_start) as usize;
            let qg = &query[q_lo..nxt.read_start as usize];
            let tg = ref_seq.slice(t_lo, nxt.ref_start as usize, buf);
            score += cached_gap_score(qg, tg, cfg);
        }
    }

    let last = mems.last().unwrap();
    let q3 = (qlen - last.read_end()).max(0);

    // 5' flank: read before the first MEM, anchored on its right at the MEM. No
    // read base of the other flank can score more than a match.
    let first = &mems[0];
    if first.read_start > 0 {
        let qf = &query[0..first.read_start as usize];
        let r_lo = (first.ref_start - first.read_start - cfg.indel_margin as i32).max(0);
        let r_hi = first.ref_start.max(0);
        let tf = ref_seq.slice(r_lo as usize, r_hi as usize, buf);
        let need = floor + 1 - score - q3 * m;
        let s = cached_flank_score(qf, tf, cfg, /*anchor_right=*/ true, need);
        if s < need {
            return floor;
        }
        score += s;
    }

    // 3' flank: read after the last MEM, anchored on its left at the MEM.
    if q3 > 0 {
        let qf = &query[last.read_end() as usize..qlen as usize];
        let r_hi =
            (last.ref_end() + (qlen - last.read_end()) + cfg.indel_margin as i32).min(reflen);
        let tf = ref_seq.slice(last.ref_end() as usize, r_hi as usize, buf);
        let need = floor + 1 - score;
        let s = cached_flank_score(qf, tf, cfg, /*anchor_right=*/ false, need);
        if s < need {
            return floor;
        }
        score += s;
    }

    score
}

/// 5x5 DNA5 scoring matrix (match diagonal, mismatch off-diagonal, N-N = 0).
fn dna5_mat(cfg: &AlignConfig) -> [i8; 25] {
    let mut mat = [-cfg.mismatch_pen; 25];
    for i in 0..5 {
        mat[i * 5 + i] = cfg.match_score;
    }
    mat[24] = 0;
    mat
}

/// Global DP score of an inter-MEM gap (both substrings fully consumed). The
/// band is widened to guarantee the alignment can reach the corner.
fn ksw2_gap_global(qg: &[u8], tg: &[u8], cfg: &AlignConfig) -> i32 {
    use ksw2rs::{Extz2Input, KSW_EZ_NO_MAX, KSW_EZ_RIGHT, KSW_EZ_SCORE_ONLY, KSW_NEG_INF};
    if qg.is_empty() {
        return -(cfg.gap_open_pen as i32 + tg.len() as i32 * cfg.gap_extend_pen as i32);
    }
    if tg.is_empty() {
        return -(cfg.gap_open_pen as i32 + qg.len() as i32 * cfg.gap_extend_pen as i32);
    }
    let mat = dna5_mat(cfg);
    let w = cfg
        .bandwidth
        .max((qg.len() as i32 - tg.len() as i32).abs() + 4);
    let score = KSW_SCRATCH.with(|cell| {
        let KswScratch {
            aligner,
            query,
            target,
        } = &mut *cell.borrow_mut();
        dna5_encode_into(qg, query);
        dna5_encode_into(tg, target);
        let input = Extz2Input {
            query,
            target,
            m: 5,
            mat: &mat,
            q: cfg.gap_open_pen,
            e: cfg.gap_extend_pen,
            w,
            zdrop: -1,
            end_bonus: 0,
            // Mapping only needs the score, not the CIGAR — score-only mode skips
            // the O(qlen·tlen) traceback-matrix fill and backtrack pass; and only
            // `score` is read, so the overall maximum is not tracked either.
            flag: KSW_EZ_RIGHT | KSW_EZ_SCORE_ONLY | KSW_EZ_NO_MAX,
        };
        aligner.align(&input).score
    });
    if score > KSW_NEG_INF {
        score
    } else {
        // Corner unreachable: approximate by matching the common prefix length.
        let common = qg.len().min(tg.len()) as i32;
        common * cfg.match_score as i32 - (common * cfg.mismatch_pen as i32)
    }
}

/// Extension score of a read flank, anchored at the MEM-adjacent end: the read
/// flank must be fully consumed; the reference may extend freely outward. For a
/// 5' flank (`anchor_right`) the sequences are reversed so the anchor is on the
/// left, matching ksw2's left-anchored extension.
#[cfg(test)]
fn ksw2_flank_extend(qf: &[u8], tf: &[u8], cfg: &AlignConfig, anchor_right: bool) -> i32 {
    ksw2_flank_extend_in_band(
        qf,
        tf,
        cfg,
        anchor_right,
        cfg.bandwidth.max(qf.len() as i32),
    )
}

/// [`ksw2_flank_extend`] restricted to `band` diagonals either side of the anchor.
fn ksw2_flank_extend_in_band(
    qf: &[u8],
    tf: &[u8],
    cfg: &AlignConfig,
    anchor_right: bool,
    band: i32,
) -> i32 {
    use ksw2rs::{Extz2Input, KSW_EZ_NO_MAX, KSW_EZ_RIGHT, KSW_EZ_SCORE_ONLY, KSW_NEG_INF};
    if qf.is_empty() {
        return 0;
    }
    if tf.is_empty() {
        // No reference left: the whole flank overhangs the transcript end, which
        // is exactly what both soft-clip modes clip for free.
        if cfg.softclip || cfg.softclip_overhangs {
            return 0;
        }
        return -(cfg.gap_open_pen as i32 + qf.len() as i32 * cfg.gap_extend_pen as i32);
    }
    let mat = dna5_mat(cfg);
    // `max` is only the fallback for a flank with no valid extension: it is not
    // tracked, and the DP runs again in the (band-clipped) case that needs it.
    let run = |flag: u32| {
        KSW_SCRATCH.with(|cell| {
            let KswScratch {
                aligner,
                query,
                target,
            } = &mut *cell.borrow_mut();
            if anchor_right {
                dna5_encode_rev_into(qf, query);
                dna5_encode_rev_into(tf, target);
            } else {
                dna5_encode_into(qf, query);
                dna5_encode_into(tf, target);
            }
            let input = Extz2Input {
                query,
                target,
                m: 5,
                mat: &mat,
                q: cfg.gap_open_pen,
                e: cfg.gap_extend_pen,
                w: band,
                zdrop: -1,
                end_bonus: 0,
                // Score-only: we read `mqe`/`mte`/`max`, never the CIGAR (see
                // ksw2_gap_global).
                flag,
            };
            let ez = aligner.align(&input);
            (ez.mqe, ez.mte, ez.max as i32)
        })
    };
    let (mut mqe, mut mte, mut max_score) = run(KSW_EZ_RIGHT | KSW_EZ_SCORE_ONLY | KSW_EZ_NO_MAX);
    let extended = if cfg.softclip || cfg.softclip_overhangs {
        mqe.max(mte)
    } else {
        mqe
    };
    if extended <= KSW_NEG_INF {
        (mqe, mte, max_score) = run(KSW_EZ_RIGHT | KSW_EZ_SCORE_ONLY);
    }
    // Soft-clip semantics mirror PuffAligner's flank `part_score` (mqe = read
    // flank fully consumed, reference free to overhang; mte = reference fully
    // consumed, read free to overhang the transcript end):
    //   none      -> mqe              (full read flank must align)
    //   overhangs  -> max(mqe, mte)    (clip only bases past a transcript end)
    //   full       -> max(mqe, mte, -pen) (clip read ends for `softclip_penalty`)
    // `--softclip` implies `--softclipOverhangs`. `ez.max` is the fallback when
    // neither extension is valid (e.g. band-clipped), matching the prior guard.
    if cfg.softclip {
        let s = mqe.max(mte);
        if s > KSW_NEG_INF {
            s.max(cfg.clip_floor())
        } else {
            max_score.max(cfg.clip_floor())
        }
    } else if cfg.softclip_overhangs {
        let s = mqe.max(mte);
        if s > KSW_NEG_INF {
            s
        } else {
            max_score
        }
    } else if mqe > KSW_NEG_INF {
        mqe
    } else {
        max_score
    }
}

fn cached_gap_score(qg: &[u8], tg: &[u8], cfg: &AlignConfig) -> i32 {
    if qg.is_empty() && tg.is_empty() {
        return 0;
    }
    GAP_CACHE.with(|c| {
        // Probe with the borrowed slices; nothing is allocated unless we miss.
        if let Some(s) = c.borrow().get(GapKind::Gap, qg, tg) {
            return s;
        }
        let s = ksw2_gap_global(qg, tg, cfg);
        c.borrow_mut().insert(GapKind::Gap, qg, tg, s);
        s
    })
}

/// What [`flank_shortcut`] established about a flank.
enum FlankShortcut<'a> {
    /// the DP's score, without running it
    Score(i32),
    /// no alignment reaches the score asked for
    Below,
    /// the DP's cache key (the reference it could need whatever is asked for),
    /// and the reference and band it needs for this request
    Target(&'a [u8], &'a [u8], i32),
}

/// Settle a read flank from its ungapped alignment where the scoring allows.
///
/// The flank must be fully consumed, so the ungapped path scores `s0`, the sum
/// over its bases. A path with a gap consuming `d` extra reference bases scores
/// at most `ma·q − go − ge·d`: every read base scores at most `ma`, and it pays
/// for at least one gap. So if `s0` reaches `ma·q − go − ge` no gap can beat it
/// and `s0` is the DP's answer, and otherwise only `d < (ma·q − s0 − go) / ge`
/// can, which bounds the reference the DP needs far below the indel margin it
/// is handed. A path leaving the diagonal by `d` pays the same, so `d` also
/// bounds the band. Both hold exactly, so this cannot change a score.
///
/// A caller that rejects anything under `need` raises the bar the same way: a
/// path scoring less than `max(s0, need)` is of no use to it.
///
/// Soft-clipping also reads the DP's `mte` and `max`, which a shorter target
/// would change, and a reference shorter than the flank has no ungapped path.
#[inline]
fn flank_shortcut<'a>(
    qf: &[u8],
    tf: &'a [u8],
    cfg: &AlignConfig,
    anchor_right: bool,
    need: i32,
) -> FlankShortcut<'a> {
    let wide = cfg.bandwidth.max(qf.len() as i32);
    let (ma, mp) = (cfg.match_score as i32, cfg.mismatch_pen as i32);
    let (go, ge) = (cfg.gap_open_pen as i32, cfg.gap_extend_pen as i32);
    if cfg.softclip
        || cfg.softclip_overhangs
        || tf.len() < qf.len()
        || ma < 0
        || mp < -ma
        || go <= 0
        || ge <= 0
    {
        return FlankShortcut::Target(tf, tf, wide);
    }
    // An ambiguous base on the diagonal goes to the DP: its SIMD kernels score
    // those by their own rule, not from the matrix. Elsewhere it is no matter,
    // since no such score exceeds `ma`.
    let (q_diag, t_diag) = if anchor_right {
        (qf, &tf[tf.len() - qf.len()..])
    } else {
        (qf, &tf[..qf.len()])
    };
    let (mut s0, mut ambiguous) = (0i32, false);
    for (&a, &b) in q_diag.iter().zip(t_diag) {
        let (a, b) = (DNA5_LUT[a as usize], DNA5_LUT[b as usize]);
        ambiguous |= a == 4 || b == 4;
        s0 += if a == b { ma } else { -mp };
    }
    if ambiguous {
        return FlankShortcut::Target(tf, tf, wide);
    }
    let room = ma * qf.len() as i32 - s0 - go;
    if room <= ge {
        return if s0 >= need {
            FlankShortcut::Score(s0)
        } else {
            FlankShortcut::Below
        };
    }
    if s0 < need && ma * qf.len() as i32 - go - ge < need {
        // Not even a single-base gap gets there, and the diagonal did not.
        return FlankShortcut::Below;
    }
    let keep_for = |d: i32| {
        let keep = (qf.len() + d as usize).min(tf.len());
        if anchor_right {
            &tf[tf.len() - keep..]
        } else {
            &tf[..keep]
        }
    };
    let band = (room - (need - s0).max(0)) / ge;
    FlankShortcut::Target(keep_for(room / ge), keep_for(band), wide.min(band))
}

/// Whether a soft-clip mode scores this flank as the plain (clip-free) flank
/// score: `max(mqe, mte)` is `mqe` under `--softclipOverhangs`, and
/// `max(mqe, mte, f)` is `max(mqe, f)` under `--softclip`, where `f` is
/// [`AlignConfig::clip_floor`].
///
/// `mte` consumes the whole reference flank with at most the `q` read bases, so
/// once the reference is longer than the read flank (by `d >= 1`) the path pays
/// for a gap: `mte <= ma·q − go − ge·d`. The only `mte` cell without a gap, when
/// `d = 0`, is the diagonal end that `mqe` already holds. The ungapped diagonal
/// scores `s0 <= mqe`, so `mte` cannot win once that bound is at most `s0`
/// (`max(s0, f)` for `--softclip`). With the indel margin a flank away from a
/// transcript end has `d = 32`, so this holds for every flank the read could
/// still be accepted with; near an end the reference is cut short and the
/// soft-clip DP runs.
///
/// Every condition holds exactly, so this cannot change a score.
fn clip_is_moot(qf: &[u8], tf: &[u8], cfg: &AlignConfig, anchor_right: bool) -> bool {
    let (ma, mp) = (cfg.match_score as i32, cfg.mismatch_pen as i32);
    let (go, ge) = (cfg.gap_open_pen as i32, cfg.gap_extend_pen as i32);
    if tf.len() < qf.len() || ma < 0 || mp < -ma || go <= 0 || ge <= 0 {
        return false;
    }
    let q = qf.len() as i32;
    let d = ((tf.len() - qf.len()) as i32).max(1);
    let bound = ma * q - go - ge * d;
    // Cheapest first: when the bound is under any diagonal score (a base scores
    // at least `-mp`, or ksw2's `-ge` for an ambiguous one), or under the clip
    // floor, `s0` is not needed.
    let diag_min = -mp.max(ge) * q;
    if bound
        <= if cfg.softclip {
            cfg.clip_floor().max(diag_min)
        } else {
            diag_min
        }
    {
        return true;
    }
    let t_diag = if anchor_right {
        &tf[tf.len() - qf.len()..]
    } else {
        &tf[..qf.len()]
    };
    let mut s0 = 0i32;
    for (&a, &b) in qf.iter().zip(t_diag) {
        let (a, b) = (DNA5_LUT[a as usize], DNA5_LUT[b as usize]);
        // ksw2 scores ambiguous bases by its own rule, so `s0` would not be a
        // path score the DP is sure to see.
        if a == 4 || b == 4 {
            return false;
        }
        s0 += if a == b { ma } else { -mp };
    }
    bound
        <= if cfg.softclip {
            s0.max(cfg.clip_floor())
        } else {
            s0
        }
}

/// The flank's score if it reaches `need`, otherwise some score below `need`.
fn cached_flank_score(
    qf: &[u8],
    tf: &[u8],
    cfg: &AlignConfig,
    anchor_right: bool,
    need: i32,
) -> i32 {
    if qf.is_empty() {
        return 0;
    }
    let clipping = cfg.softclip || cfg.softclip_overhangs;
    if clipping && clip_is_moot(qf, tf, cfg, anchor_right) {
        // Away from a transcript end the soft-clip modes reduce to the plain
        // flank score (`--softclip` floored at the clip floor), which the
        // shortcuts serve.
        let plain = AlignConfig {
            softclip: false,
            softclip_overhangs: false,
            ..cfg.clone()
        };
        if !cfg.softclip {
            return cached_flank_score(qf, tf, &plain, anchor_right, need);
        }
        // max(mqe, f): only an mqe above the floor `f` matters, and it matters
        // from `need` up. Below `n1` either both are under `need` (any score
        // under `need` will do) or `need <= f` and the answer is `f`.
        let f = cfg.clip_floor();
        let n1 = need.max(f + 1);
        let r = cached_flank_score(qf, tf, &plain, anchor_right, n1);
        return if r >= n1 || need > f { r } else { f };
    }
    // Most flanks are settled without a DP, and the rest need far less of the
    // reference than they are given.
    let (key, tf, band) = match flank_shortcut(qf, tf, cfg, anchor_right, need) {
        FlankShortcut::Score(s) => return s,
        FlankShortcut::Below => return need - 1,
        FlankShortcut::Target(key, t, band) => (key, t, band),
    };
    // The anchor side selects a different DP, so it is part of the key.
    let (kind, below) = match (anchor_right, clipping) {
        (true, false) => (GapKind::FlankRightAnchored, GapKind::FlankRightBelow),
        (false, false) => (GapKind::FlankLeftAnchored, GapKind::FlankLeftBelow),
        (true, true) => (GapKind::FlankRightClip, GapKind::FlankRightClipBelow),
        (false, true) => (GapKind::FlankLeftClip, GapKind::FlankLeftClipBelow),
    };
    GAP_CACHE.with(|c| {
        {
            let c = c.borrow();
            if let Some(s) = c.get(kind, qf, key) {
                return s;
            }
            // A rejected flank recurs across the candidates of a read.
            if c.get(below, qf, key).is_some_and(|b| b <= need) {
                return need - 1;
            }
        }
        let s = ksw2_flank_extend_in_band(qf, tf, cfg, anchor_right, band);
        // Under `need` the band may have cut off the true score, which is then
        // only known to be under `need`.
        if s >= need {
            c.borrow_mut().insert(kind, qf, key, s);
        } else {
            c.borrow_mut().lower(below, qf, key, need);
        }
        s
    })
}

/// DNA5 lookup table: `DNA5_LUT[b]` is the 2-bit code for ACGT (upper/lower) and
/// 4 for anything else. A single table load per base beats the per-base `match`
/// (a chain of compares) on the alignment hot path, where encoding the read and
/// reference window is a measurable share of full-length scoring.
static DNA5_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

fn dna5_encode_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().map(|&b| DNA5_LUT[b as usize]));
}

/// Like [`dna5_encode_into`] but emits the codes in reverse order. Note this
/// only reverses — it does *not* complement — so the per-base LUT applies
/// unchanged (the caller has already oriented the sequence).
fn dna5_encode_rev_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().rev().map(|&b| DNA5_LUT[b as usize]));
}

/// ksw2 score, matching C++ salmon's banded `ksw_extz2_sse` configuration
/// (`KSW_EZ_RIGHT | KSW_EZ_SCORE_ONLY`, gapo/gape, bandwidth, z-drop off). Uses
/// `mqe` — the max score reaching the query end — i.e. the read aligned in full
/// with the reference free to overhang, within the band around the chain
/// diagonal. This narrow band is what makes salmon reject off-diagonal /
/// large-indel placements that a wide-band aligner would accept.
fn ksw2_align_score(query: &[u8], rwin: &[u8], cfg: &AlignConfig) -> i32 {
    use ksw2rs::{Extz2Input, KSW_EZ_RIGHT, KSW_EZ_SCORE_ONLY, KSW_NEG_INF};
    // 5x5 DNA5 scoring matrix: match on the diagonal, mismatch off, N-N = 0.
    let mut mat = [-cfg.mismatch_pen; 25];
    for i in 0..5 {
        mat[i * 5 + i] = cfg.match_score;
    }
    mat[24] = 0;
    let (mqe, max_score) = KSW_SCRATCH.with(|cell| {
        let KswScratch {
            aligner,
            query: q_enc,
            target: t_enc,
        } = &mut *cell.borrow_mut();
        dna5_encode_into(query, q_enc);
        dna5_encode_into(rwin, t_enc);
        let input = Extz2Input {
            query: q_enc,
            target: t_enc,
            m: 5,
            mat: &mat,
            q: cfg.gap_open_pen,
            e: cfg.gap_extend_pen,
            w: cfg.bandwidth,
            zdrop: -1,
            end_bonus: 0,
            flag: KSW_EZ_RIGHT | KSW_EZ_SCORE_ONLY,
        };
        let ez = aligner.align(&input);
        (ez.mqe, ez.max as i32)
    });
    // `mqe` is the best score with the entire query consumed (the read aligned
    // fully). Fall back to the local max if the query end was never reached
    // within the band.
    if mqe > KSW_NEG_INF {
        mqe
    } else {
        max_score
    }
}

/// Result of placing a read anywhere within a reference window.
#[derive(Debug, Clone, Copy)]
pub struct WindowAlignment {
    pub score: i32,
    pub valid: bool,
    /// reference column (within the window) where the read alignment ends
    pub end_col: usize,
}

/// Align `query` as a substring of `window` (free reference gaps at both ends),
/// as orphan recovery does, where the mate's position within a fragment-length
/// window is unknown. The query must align in full; the reference may overhang
/// on either side for free, and the best reference end column is reported.
///
/// This is a "fitting" affine-gap alignment (global on the query, free ends on
/// the reference), as a plain scalar DP over the whole window. It is the
/// definition [`find_in_window`], which recovery calls, must agree with.
/// Returns `None` if either sequence is empty.
pub fn align_in_window(query: &[u8], window: &[u8], cfg: &AlignConfig) -> Option<WindowAlignment> {
    if query.is_empty() || window.is_empty() {
        return None;
    }
    let n = query.len();
    let m = window.len();
    let ma = cfg.match_score as i32;
    let mp = cfg.mismatch_pen as i32;
    let go = cfg.gap_open_pen as i32;
    let ge = cfg.gap_extend_pen as i32;
    const NEG: i32 = i32::MIN / 4;

    // Rolling DP rows over reference columns 0..=m.
    //  h[j]  = best score with query[0..i] consumed, alignment ending at ref col j
    //  ix[j] = best such score ending in a gap that consumed a query base (no ref)
    // Free reference start: row i=0 is 0 for every column, so the read may begin
    // opposite any reference position at no cost.
    let mut h_prev = vec![0i32; m + 1];
    let mut ix_prev = vec![NEG; m + 1];
    let mut h_cur = vec![0i32; m + 1];
    let mut ix_cur = vec![NEG; m + 1];

    for i in 1..=n {
        // Column 0: the read cannot be placed entirely left of the window.
        h_cur[0] = NEG;
        ix_cur[0] = NEG;
        let mut iy = NEG; // gap consuming a reference base (deletion in the read)

        // Case-insensitive like the rest of the mapper: reads reach here raw.
        let qi = query[i - 1].to_ascii_uppercase();
        for j in 1..=m {
            let s = if qi == window[j - 1].to_ascii_uppercase() {
                ma
            } else {
                -mp
            };
            let diag = h_prev[j - 1].saturating_add(s);
            ix_cur[j] = (h_prev[j].saturating_sub(go))
                .max(ix_prev[j].saturating_sub(ge))
                .max(NEG);
            iy = (h_cur[j - 1].saturating_sub(go))
                .max(iy.saturating_sub(ge))
                .max(NEG);
            h_cur[j] = diag.max(ix_cur[j]).max(iy).max(NEG);
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut ix_prev, &mut ix_cur);
    }

    // Query fully consumed; reference free to end anywhere → best over all columns.
    let mut best = NEG;
    let mut end_col = 0usize;
    for j in 1..=m {
        if h_prev[j] > best {
            best = h_prev[j];
            end_col = j;
        }
    }
    Some(WindowAlignment {
        score: best,
        valid: best > min_accepted_score(n, cfg),
        end_col,
    })
}

/// [`align_in_window`] for a caller that only wants a *valid* placement: `Some`
/// with the same score and end column exactly when `align_in_window` reports
/// `valid`, `None` otherwise. Orphan recovery discards invalid placements, so
/// this is what it calls.
///
/// Exact shortcuts make it cheap, all resting on how much an alignment may
/// lose against a perfect one and still be accepted:
///
/// - A valid alignment leaves enough of the query's q-grams intact, all on
///   diagonals close to its own (see `Seeds::ranges`). So only the parts of
///   the window around such q-gram hits are searched, and a window without
///   enough hits is not searched at all.
/// - The ungapped (or narrowly banded) alignment on the most hit diagonal is
///   a real one, so the search need only look for alignments scoring as much.
/// - The DP skips the cells that cannot reach that score (see `window_dp`).
pub fn find_in_window(
    query: &[u8],
    window: &[u8],
    cfg: &AlignConfig,
    scratch: &mut WindowScratch,
) -> Option<WindowAlignment> {
    if query.is_empty() || window.is_empty() {
        return None;
    }
    let ma = cfg.match_score as i32;
    let mp = cfg.mismatch_pen as i32;
    let go = cfg.gap_open_pen as i32;
    let ge = cfg.gap_extend_pen as i32;
    // Both shortcuts need every step to add at most `match_score` and gaps to
    // cost at least `ge > 0` per base; the DP's gap recurrence needs `go >= ge`.
    if ma < 0 || mp < 0 || ge <= 0 || go < ge {
        return align_in_window(query, window, cfg).filter(|a| a.valid);
    }
    let WindowScratch { win, seeds, dp } = scratch;
    win.clear();
    win.extend(window.iter().map(u8::to_ascii_uppercase));
    if !seeds.ranges(query, win, cfg) {
        let all = (i32::MIN / 4, i32::MAX / 4);
        return window_dp(query, win, all, i32::MIN, cfg, &mut dp.rows).map(|(score, end_col)| {
            WindowAlignment {
                score,
                valid: true,
                end_col,
            }
        });
    }
    // First a narrow search around each group's most hit diagonal (widened to
    // where an alignment overhanging an end of the window must start or end):
    // what it finds is a real alignment, so the best scores at least as much,
    // and the parts need only look for alignments reaching that. A typical
    // placement has few indels, and is found here.
    let mut floor = i32::MIN;
    let (n, m) = (query.len() as i32, win.len() as i32);
    for &d in &seeds.modes {
        if d >= 0 && d + n <= m {
            // the ungapped alignment on that diagonal
            let score: i32 = query
                .iter()
                .zip(&win[d as usize..])
                .map(|(&a, &b)| if a.to_ascii_uppercase() == b { ma } else { -mp })
                .sum();
            floor = floor.max(score);
            continue;
        }
        let (d_lo, d_hi) = (d.min(m - n) - FLOOR_BAND, d.max(0) + FLOOR_BAND);
        let lo = d_lo.max(0);
        let hi = (n + d_hi).min(m);
        if lo >= hi {
            continue;
        }
        let part = &win[lo as usize..hi as usize];
        if let Some((score, _)) = dp.run(query, part, (d_lo - lo, d_hi - lo), i32::MIN, cfg) {
            floor = floor.max(score);
        }
    }
    // Each part holds every valid alignment whose hits it was built from, with
    // its exact score, and only real alignments; so the best over the parts,
    // at the leftmost end reaching it, is the full window's.
    let mut best: Option<(i32, usize)> = None;
    for &(lo, hi, diags) in &seeds.ranges {
        if let Some((score, end)) = dp.run(query, &win[lo..hi], diags, floor, cfg) {
            let end = lo + end;
            if best.is_none_or(|(s, e)| score > s || (score == s && end < e)) {
                best = Some((score, end));
            }
        }
    }
    best.map(|(score, end_col)| WindowAlignment {
        score,
        valid: true,
        end_col,
    })
}

/// The pruned DP behind [`find_in_window`]: the best score of `query` fitted
/// into `win` (uppercase) with every cell on a diagonal (column - row) in
/// `diags`, and the leftmost end column reaching it, if that score is above
/// the acceptance threshold and at least `floor`; `None` when no end is.
///
/// Every row adds at most `match_score`, so a cell whose score plus
/// `match_score` per remaining query base is below that bar cannot be on a
/// wanted alignment (call it dead). Every cell on the best path to a wanted end is
/// live, and is computed exactly from its live predecessors, so treating dead
/// cells as `-inf` changes no wanted end. Each row is computed only over the
/// columns the previous row's live cells can reach, and the search stops when
/// a row has none.
fn window_dp(
    query: &[u8],
    win: &[u8],
    diags: (i32, i32),
    floor: i32,
    cfg: &AlignConfig,
    buf: &mut DpRows,
) -> Option<(i32, usize)> {
    let n = query.len();
    let m = win.len();
    if m == 0 {
        return None;
    }
    let ma = cfg.match_score as i32;
    let mp = cfg.mismatch_pen as i32;
    let go = cfg.gap_open_pen as i32;
    let ge = cfg.gap_extend_pen as i32;
    // Far below any real score, and far enough above i32::MIN that the few
    // penalties subtracted from it before it is overwritten cannot overflow.
    const NEG: i32 = i32::MIN / 4;
    // an end is wanted when its score exceeds this
    let bar = min_accepted_score(n, cfg).max(floor.saturating_sub(1));

    let DpRows {
        h_prev,
        ix_prev,
        h_cur,
        ix_cur,
    } = buf;
    // Row 0: the read may start opposite any reference column for free.
    h_prev.clear();
    h_prev.resize(m + 1, 0);
    ix_prev.clear();
    ix_prev.resize(m + 1, NEG);
    h_cur.clear();
    h_cur.resize(m + 1, NEG);
    ix_cur.clear();
    ix_cur.resize(m + 1, NEG);

    // Live columns of the previous row. Outside them, and one column past
    // either end, the previous row holds `NEG` or a dead cell's score; both are
    // at most the true score, which is all the argument above needs.
    let (mut lo, mut hi) = (0usize, m);
    for i in 1..=n {
        // A cell in this row is live when its score exceeds this.
        let live = bar - ma * (n - i) as i32;
        let qi = query[i - 1].to_ascii_uppercase();
        // Cells off `diags` are dead too. Both limits only grow from row to
        // row, so the columns either side of a row stay `NEG` or computed.
        let first = lo.max(1).max((i as i32 + diags.0).max(0) as usize);
        let end = ((i as i32 + diags.1).max(0) as usize).min(m);
        let last = (hi + 1).min(end);
        if first > last {
            return None;
        }
        h_cur[first - 1] = NEG;
        ix_cur[first - 1] = NEG;
        // Everything but a reference gap: the diagonal and a gap consuming a
        // query base (`ix`), neither of which depends on this row.
        {
            let len = last + 1 - first;
            let h_diag = &h_prev[first - 1..first - 1 + len];
            let h_up = &h_prev[first..first + len];
            let ix_up = &ix_prev[first..first + len];
            let w = &win[first - 1..first - 1 + len];
            let h_out = &mut h_cur[first..first + len];
            let ix_out = &mut ix_cur[first..first + len];
            for k in 0..len {
                let s = if qi == w[k] { ma } else { -mp };
                let ix = (h_up[k] - go).max(ix_up[k] - ge);
                ix_out[k] = ix;
                h_out[k] = (h_diag[k] + s).max(ix);
            }
        }
        // Then reference gaps, along the row. With `go >= ge` reopening a gap
        // never beats extending one, so the best gap into column `j` is
        // `max over k < j of d[k] - go - ge*(j-1-k)`, `d` being the score
        // before gaps: a running maximum of `d[k] + ge*k`, which keeps the
        // loop-carried work to one `max` per cell.
        let run = gap_pass(&mut h_cur[first..=last], first as i32, go, ge);
        let row = &h_cur[first..=last];
        // gaps past the last column only lose score, so a row with no live
        // cell in it has none at all
        let new_lo = first + row.iter().position(|&h| h > live)?;
        let mut new_hi = first + row.iter().rposition(|&h| h > live).unwrap();
        // Past the previous row's live columns only a reference gap opened in
        // this row can still be live; it only loses score, so stop once dead.
        let mut j = last + 1;
        while j <= end {
            let iy = run - go - ge * (j as i32 - 1);
            if iy <= live {
                break;
            }
            h_cur[j] = iy;
            ix_cur[j] = NEG;
            new_hi = j;
            j += 1;
        }
        if j <= m {
            h_cur[j] = NEG;
            ix_cur[j] = NEG;
        }
        lo = new_lo;
        hi = new_hi;
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(ix_prev, ix_cur);
    }

    // Live cells in the last row are exactly the wanted ends, with their exact
    // scores; every other end scores at most the bar.
    let mut best = (NEG, 0usize);
    for (j, &h) in h_prev.iter().enumerate().take(hi + 1).skip(lo) {
        if h > best.0 {
            best = (h, j);
        }
    }
    Some(best)
}

/// The reference-gap pass of [`window_dp`] over `row`, whose first cell is
/// column `first`: each cell's score before gaps `d` becomes the larger of it
/// and the best gap into the cell, `max over k < j of d[k] - go - ge*(j-1-k)`.
/// Returns the running maximum of `d[k] + ge*k` over the row, for the gaps
/// past it. Whole chunks of four columns go through [`gap_scan4`] where the
/// target has it, the rest through [`gap_pass_scalar`].
fn gap_pass(row: &mut [i32], first: i32, go: i32, ge: i32) -> i32 {
    let (run, rest) = gap_scan4(row, first, go, ge);
    gap_pass_scalar(&mut row[(rest - first) as usize..], rest, go, ge, run)
}

/// [`gap_pass`] one column at a time, carrying `run` in from the columns
/// before `row`: the reference the vector versions must match.
fn gap_pass_scalar(row: &mut [i32], first: i32, go: i32, ge: i32, mut run: i32) -> i32 {
    for (j, h) in (first..).zip(row) {
        let d = *h;
        *h = d.max(run - go - ge * (j - 1));
        run = run.max(d + ge * j);
    }
    run
}

// The vector versions of the pass take four columns at a time: prefix maxima
// of `e = d[k] + ge*k` within the chunk by two maxes with `e` shifted one and
// two lanes (shifting in `NEG`), then one max with the carry from the chunks
// before. Lane `l` of a chunk at column `j0` is column `j0 + l`. Each returns
// the running maximum and the first column it left to the scalar pass.
// Integer `max`, `add` and `sub` are exact, so the scores are the scalar
// pass's.

/// [`gap_pass`]'s whole chunks of four columns, with SSE4.1.
#[cfg(all(target_arch = "x86_64", target_feature = "sse4.1"))]
#[allow(unsafe_code)] // SSE4.1 intrinsics; see the SAFETY note
fn gap_scan4(row: &mut [i32], first: i32, go: i32, ge: i32) -> (i32, i32) {
    use std::arch::x86_64::*;
    const NEG: i32 = i32::MIN / 4;
    let mut j0 = first;
    // SAFETY: SSE4.1 is enabled at compile time, and every load and store is
    // an unaligned one of exactly the four `i32`s of `c`.
    unsafe {
        let negv = _mm_set1_epi32(NEG);
        let mut runv = negv;
        let mut jv = _mm_setr_epi32(ge * j0, ge * (j0 + 1), ge * (j0 + 2), ge * (j0 + 3));
        let step = _mm_set1_epi32(4 * ge);
        let open = _mm_set1_epi32(go - ge);
        for c in row.as_chunks_mut::<4>().0 {
            let d = _mm_loadu_si128(c.as_ptr() as *const __m128i);
            let e = _mm_add_epi32(d, jv);
            // [NEG, e0, e1, e2] and [NEG, NEG, p0, p1]
            let p = _mm_max_epi32(e, _mm_alignr_epi8(e, negv, 12));
            let p = _mm_max_epi32(p, _mm_alignr_epi8(p, negv, 8));
            // the maximum over the columns before each lane: [run, p0, p1, p2]
            let before = _mm_max_epi32(_mm_alignr_epi8(p, runv, 12), runv);
            // before - go - ge*(j - 1) = before - (ge*j + go - ge)
            let h = _mm_max_epi32(d, _mm_sub_epi32(before, _mm_add_epi32(jv, open)));
            _mm_storeu_si128(c.as_mut_ptr() as *mut __m128i, h);
            runv = _mm_max_epi32(runv, _mm_shuffle_epi32(p, 0xFF));
            jv = _mm_add_epi32(jv, step);
            j0 += 4;
        }
        (_mm_cvtsi128_si32(runv), j0)
    }
}

/// [`gap_pass`]'s whole chunks of four columns, with NEON (baseline on
/// aarch64): the SSE4.1 version lane for lane.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[allow(unsafe_code)] // NEON intrinsics; see the SAFETY note
fn gap_scan4(row: &mut [i32], first: i32, go: i32, ge: i32) -> (i32, i32) {
    use std::arch::aarch64::*;
    const NEG: i32 = i32::MIN / 4;
    let mut j0 = first;
    // SAFETY: NEON is enabled at compile time, and every load and store is
    // one of exactly the four `i32`s of `c`.
    unsafe {
        let negv = vdupq_n_s32(NEG);
        let mut runv = negv;
        let lanes = [ge * j0, ge * (j0 + 1), ge * (j0 + 2), ge * (j0 + 3)];
        let mut jv = vld1q_s32(lanes.as_ptr());
        let step = vdupq_n_s32(4 * ge);
        let open = vdupq_n_s32(go - ge);
        for c in row.as_chunks_mut::<4>().0 {
            let d = vld1q_s32(c.as_ptr());
            let e = vaddq_s32(d, jv);
            // `vextq_s32(a, b, n)` is lanes `n..4` of `a` then `0..n` of `b`:
            // [NEG, e0, e1, e2] and [NEG, NEG, p0, p1]
            let p = vmaxq_s32(e, vextq_s32::<3>(negv, e));
            let p = vmaxq_s32(p, vextq_s32::<2>(negv, p));
            // the maximum over the columns before each lane: [run, p0, p1, p2]
            let before = vmaxq_s32(vextq_s32::<3>(runv, p), runv);
            // before - go - ge*(j - 1) = before - (ge*j + go - ge)
            let h = vmaxq_s32(d, vsubq_s32(before, vaddq_s32(jv, open)));
            vst1q_s32(c.as_mut_ptr(), h);
            runv = vmaxq_s32(runv, vdupq_laneq_s32::<3>(p));
            jv = vaddq_s32(jv, step);
            j0 += 4;
        }
        (vgetq_lane_s32::<0>(runv), j0)
    }
}

/// Without SSE4.1 or NEON the scalar pass does all of the row.
#[cfg(not(any(
    all(target_arch = "x86_64", target_feature = "sse4.1"),
    all(target_arch = "aarch64", target_feature = "neon")
)))]
fn gap_scan4(_row: &mut [i32], first: i32, _go: i32, _ge: i32) -> (i32, i32) {
    (i32::MIN / 4, first)
}

/// Diagonals either side of a group's most hit one that [`find_in_window`]
/// searches first.
const FLOOR_BAND: i32 = 8;

/// 2-bit codes of `ACGT` (upper case only), 4 for any other byte.
static BASE_CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
};

/// Length of the q-grams [`Seeds::ranges`] looks up.
const QGRAM: usize = 7;

/// More q-gram hits than this per window base and [`Seeds::ranges`] gives up.
const MAX_HITS_PER_BASE: usize = 4;

/// Reusable buffers for [`find_in_window`].
#[derive(Debug, Default)]
pub struct WindowScratch {
    win: Vec<u8>,
    seeds: Seeds,
    dp: Parts,
}

impl WindowScratch {
    /// Forget the searches remembered so far; call when the queries change
    /// (each fragment), so the memo stays small.
    pub fn forget(&mut self) {
        if !self.dp.memo.is_empty() {
            self.dp.memo.clear();
        }
    }
}

/// [`window_dp`] remembered by its inputs. Isoforms sharing the exon where the
/// mate lies give different windows but often the same part to search.
#[derive(Debug, Default)]
struct Parts {
    /// keyed by the query length, diagonals and floor, then query and part
    memo: ahash::AHashMap<Vec<u8>, Option<(i32, usize)>>,
    key: Vec<u8>,
    rows: DpRows,
}

impl Parts {
    fn run(
        &mut self,
        query: &[u8],
        win: &[u8],
        diags: (i32, i32),
        floor: i32,
        cfg: &AlignConfig,
    ) -> Option<(i32, usize)> {
        let k = &mut self.key;
        k.clear();
        for x in [query.len() as i32, diags.0, diags.1, floor] {
            k.extend_from_slice(&x.to_le_bytes());
        }
        k.extend_from_slice(query);
        k.extend_from_slice(win);
        if let Some(&hit) = self.memo.get(k.as_slice()) {
            return hit;
        }
        let r = window_dp(query, win, diags, floor, cfg, &mut self.rows);
        self.memo.insert(k.clone(), r);
        r
    }
}

/// DP rows for [`window_dp`].
#[derive(Debug, Default)]
struct DpRows {
    h_prev: Vec<i32>,
    ix_prev: Vec<i32>,
    h_cur: Vec<i32>,
    ix_cur: Vec<i32>,
}

/// The q-gram seeding behind [`find_in_window`].
#[derive(Debug, Default)]
struct Seeds {
    /// for each q-gram code, 1 + the last query position holding it, or 0;
    /// all zero between calls
    head: Vec<u16>,
    /// 1 + the previous query position holding the same q-gram, or 0
    next: Vec<u16>,
    /// a bit per q-gram code set for the query's, a small (cached) first test
    /// before `head`; all zero between calls
    present: Vec<u64>,
    /// diagonals (window position - query position) of the q-gram hits
    hits: Vec<i32>,
    /// the parts of the window to search: `[lo, hi)` column ranges, with the
    /// diagonals to search within each (relative to `lo`)
    ranges: Vec<(usize, usize, (i32, i32))>,
    /// the most hit diagonal of each group of hits searched
    modes: Vec<i32>,
}

impl Seeds {
    /// Fill `self.ranges` with the parts of `win` (uppercase) that hold every
    /// valid placement of `query`, or return `false` when this cannot narrow
    /// the search and the whole window must be searched.
    ///
    /// An alignment loses `max_loss` points at most against a perfect one, and
    /// each event in it (mismatch, read insertion, read deletion) destroys a
    /// bounded number of the query's q-grams per point lost; every q-gram it
    /// does not destroy is a hit, an exact match on the alignment's own
    /// diagonal. So a valid alignment has at least `need` hits. Its gaps cost
    /// at least `ge` per base, so its diagonal moves by at most
    /// `reach = max_loss / ge` overall: its hits are within `reach` of each
    /// other, and its cells within `reach` of any of its hits. Grouping hits
    /// that are within `reach` of the next, an alignment's hits fall in one
    /// group, which must then have `need` hits, and its cells in the columns
    /// spanned by that group's diagonals widened by `reach`.
    ///
    /// A q-gram with a base other than `ACGT` cannot be looked up, and since
    /// the DP compares such bases by byte it may still be intact; `need` is
    /// lowered by their number.
    fn ranges(&mut self, query: &[u8], win: &[u8], cfg: &AlignConfig) -> bool {
        let q = QGRAM;
        let n = query.len();
        let m = win.len();
        if n < q || n >= u16::MAX as usize {
            return false;
        }
        let ma = cfg.match_score as i64;
        let mp = cfg.mismatch_pen as i64;
        let go = cfg.gap_open_pen as i64;
        let ge = cfg.gap_extend_pen as i64;
        let qq = q as i64;
        // q-grams destroyed per point lost, as `num / den`: a mismatch destroys
        // `q` for `ma + mp`; a read insertion of `L` bases `L + q - 1` for
        // `ma*L + go + ge*(L-1)`, a ratio largest at `L = 1` or as `L` grows;
        // a read deletion `q - 1` for at least `go`.
        let rates = [(qq, ma + mp), (qq, ma + go), (1, ma + ge), (qq - 1, go)];
        if rates.iter().any(|&(_, den)| den <= 0) {
            return false;
        }
        let (num, den) =
            rates.into_iter().fold(
                (0, 1),
                |(a, b), (c, d)| {
                    if c * b > a * d {
                        (c, d)
                    } else {
                        (a, b)
                    }
                },
            );
        self.ranges.clear();
        self.modes.clear();
        let max_loss = ma * n as i64 - min_accepted_score(n, cfg) as i64 - 1;
        if max_loss < 0 {
            return true; // not even a perfect alignment is valid
        }
        let reach = max_loss / ge;

        let code = |b: u8| {
            let c = BASE_CODE[b as usize];
            (c < 4).then_some(c as u32)
        };
        let mask = (1u32 << (2 * q)) - 1;
        self.head.resize(1 << (2 * q), 0);
        self.present.resize(1 << (2 * q - 6), 0);
        self.next.clear();
        self.next.resize(n, 0);
        // Index the query's q-grams by their start.
        let mut other = 0i64;
        let (mut h, mut run) = (0u32, 0usize);
        for (e, &b) in query.iter().enumerate() {
            match code(b.to_ascii_uppercase()) {
                Some(c) => {
                    h = (h << 2 | c) & mask;
                    run += 1;
                }
                None => run = 0,
            }
            if e + 1 < q {
                continue;
            }
            if run >= q {
                let p = e + 1 - q;
                self.next[p] = self.head[h as usize];
                self.head[h as usize] = p as u16 + 1;
                self.present[(h >> 6) as usize] |= 1 << (h & 63);
            } else {
                other += 1;
            }
        }
        let need = (n - q + 1) as i64 - max_loss * num / den - other;
        let narrow = need > 0;
        if narrow {
            // Look the window's q-grams up.
            self.hits.clear();
            let (mut h, mut run) = (0u32, 0usize);
            for (e, &b) in win.iter().enumerate() {
                match code(b) {
                    Some(c) => {
                        h = (h << 2 | c) & mask;
                        run += 1;
                    }
                    None => run = 0,
                }
                if run >= q && self.present[(h >> 6) as usize] >> (h & 63) & 1 != 0 {
                    let t = (e + 1 - q) as i32;
                    let mut p = self.head[h as usize];
                    while p != 0 {
                        self.hits.push(t - (p as i32 - 1));
                        p = self.next[p as usize - 1];
                    }
                }
            }
        }
        // Leave `head` all zero for the next call.
        let (mut h, mut run) = (0u32, 0usize);
        for &b in query {
            match code(b.to_ascii_uppercase()) {
                Some(c) => {
                    h = (h << 2 | c) & mask;
                    run += 1;
                }
                None => run = 0,
            }
            if run >= q {
                self.head[h as usize] = 0;
                self.present[(h >> 6) as usize] = 0;
            }
        }
        // A low-complexity query in a low-complexity window can hit almost
        // everywhere; then grouping would not narrow the search anyway.
        if !narrow || self.hits.len() > MAX_HITS_PER_BASE * m {
            return false;
        }

        self.hits.sort_unstable();
        let (reach, need) = (reach as i32, need as usize);
        let mut start = 0;
        while start < self.hits.len() {
            let mut end = start + 1;
            while end < self.hits.len() && self.hits[end] - self.hits[end - 1] <= reach {
                end += 1;
            }
            if end - start >= need {
                let group = &self.hits[start..end];
                let mode = group
                    .chunk_by(|a, b| a == b)
                    .max_by_key(|c| c.len())
                    .map_or(0, |c| c[0]);
                self.modes.push(mode);
                let d_lo = self.hits[start] - reach;
                let d_hi = self.hits[end - 1] + reach;
                match self.ranges.last_mut() {
                    Some(last) if d_lo <= last.2 .1 + 1 => last.2 .1 = d_hi,
                    _ => self.ranges.push((0, 0, (d_lo, d_hi))),
                }
            }
            start = end;
        }
        // Columns of the cells on diagonals `[d_lo, d_hi]`: from the free start
        // opposite column `d_lo` to row n's column `n + d_hi`.
        self.ranges.retain_mut(|(lo, hi, (d_lo, d_hi))| {
            *lo = (*d_lo).max(0) as usize;
            *hi = (n as i64 + *d_hi as i64).clamp(0, m as i64) as usize;
            *d_lo -= *lo as i32;
            *d_hi -= *lo as i32;
            lo < hi
        });
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The shortcuts must agree with the DP they replace, on the flanks they
    /// fire on and the trimmed targets they hand it, over ambiguous bases, both
    /// anchors and several scoring schemes.
    #[test]
    fn flank_shortcut_matches_the_dp() {
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        let mut rnd = move |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let (mut settled, mut trimmed, mut below) = (0, 0, 0);
        for &(ma, mp, go, ge) in &[
            (2i8, 4i8, 6i8, 2i8),
            (1, 3, 5, 1),
            (2, 1, 1, 1),
            (3, 2, 2, 3),
        ] {
            let cfg = AlignConfig {
                match_score: ma,
                mismatch_pen: mp,
                gap_open_pen: go,
                gap_extend_pen: ge,
                ..AlignConfig::default()
            };
            for _ in 0..60_000 {
                let qlen = 1 + rnd(40) as usize;
                let tlen = qlen + rnd(cfg.indel_margin as u64 + 1) as usize;
                let alphabet: &[u8] = if rnd(4) == 0 { b"ACGTN" } else { b"ACGT" };
                let mut t: Vec<u8> = (0..tlen)
                    .map(|_| alphabet[rnd(alphabet.len() as u64) as usize])
                    .collect();
                let anchor_right = rnd(2) == 0;
                // A read flank derived from the reference by a few edits, as real
                // ones are; sometimes unrelated, so large deficits occur too.
                let start = if anchor_right { tlen - qlen } else { 0 };
                let mut q = t[start..start + qlen].to_vec();
                match rnd(5) {
                    0 => q
                        .iter_mut()
                        .for_each(|b| *b = alphabet[rnd(alphabet.len() as u64) as usize]),
                    _ => {
                        for _ in 0..rnd(4) {
                            let at = rnd(q.len() as u64) as usize;
                            q[at] = alphabet[rnd(alphabet.len() as u64) as usize];
                        }
                    }
                }
                if rnd(3) == 0 {
                    // An indel, on either axis.
                    let at = rnd(q.len() as u64) as usize;
                    if rnd(2) == 0 && q.len() > 1 {
                        q.remove(at);
                    } else {
                        t.remove(start + at.min(t.len() - start - 1));
                    }
                    if t.len() < q.len() {
                        continue;
                    }
                }
                let dp = ksw2_flank_extend(&q, &t, &cfg, anchor_right);
                match flank_shortcut(&q, &t, &cfg, anchor_right, NO_FLOOR) {
                    FlankShortcut::Score(s) => {
                        settled += 1;
                        assert_eq!(s, dp, "settled {q:?} {t:?} {anchor_right} {cfg:?}");
                    }
                    FlankShortcut::Below => panic!("nothing is below no floor"),
                    FlankShortcut::Target(key, k, band) => {
                        assert_eq!(key, k);
                        trimmed += usize::from(k.len() < t.len());
                        let got = ksw2_flank_extend_in_band(&q, k, &cfg, anchor_right, band);
                        assert_eq!(got, dp, "trimmed {q:?} {t:?} {anchor_right} {cfg:?}");
                    }
                }
                // Asked for a score around the true one: exact from there up,
                // and below it otherwise.
                for need in [dp - 7, dp - 1, dp, dp + 1, dp + 2, dp + 9] {
                    let got = match flank_shortcut(&q, &t, &cfg, anchor_right, need) {
                        FlankShortcut::Score(s) => s,
                        FlankShortcut::Below => {
                            below += 1;
                            need - 1
                        }
                        FlankShortcut::Target(_, k, band) => {
                            ksw2_flank_extend_in_band(&q, k, &cfg, anchor_right, band)
                        }
                    };
                    if dp >= need {
                        assert_eq!(got, dp, "need {need} {q:?} {t:?} {anchor_right} {cfg:?}");
                    } else {
                        assert!(got < need, "need {need} got {got} dp {dp} {q:?} {t:?}");
                    }
                }
            }
        }
        assert!(
            settled > 10_000 && trimmed > 10_000 && below > 1_000,
            "{settled} {trimmed} {below}"
        );
    }

    /// Under both soft-clip modes the cached flank score (which hands flanks
    /// away from a transcript end to the clip-free shortcuts) must agree with the
    /// soft-clip DP, exactly from `need` up and below `need` otherwise.
    #[test]
    fn soft_clip_flank_score_matches_the_dp() {
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = move |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let mut moot = 0;
        for &(ma, mp, go, ge) in &[
            (2i8, 4i8, 6i8, 2i8),
            (1, 3, 5, 1),
            (2, 1, 1, 1),
            (3, 2, 2, 3),
        ] {
            for (sc, oh, pen) in [
                (true, true, 0),
                (true, true, DEFAULT_SOFTCLIP_PENALTY),
                (true, false, 3),
                (false, true, DEFAULT_SOFTCLIP_PENALTY),
            ] {
                let cfg = AlignConfig {
                    match_score: ma,
                    mismatch_pen: mp,
                    gap_open_pen: go,
                    gap_extend_pen: ge,
                    softclip: sc,
                    softclip_overhangs: oh,
                    softclip_penalty: pen,
                    ..AlignConfig::default()
                };
                let f = -i32::from(pen);
                // cached scores are keyed by bytes, not by scoring scheme
                GAP_CACHE.with(|c| c.borrow_mut().table.clear());
                for _ in 0..20_000 {
                    let qlen = 1 + rnd(60) as usize;
                    // Near a transcript end the reference is cut short (even
                    // below the read flank); elsewhere it carries the margin.
                    let tlen = match rnd(3) {
                        0 => rnd(qlen as u64 + 4) as usize,
                        _ => qlen + rnd(cfg.indel_margin as u64 + 1) as usize,
                    };
                    let alphabet: &[u8] = if rnd(4) == 0 { b"ACGTN" } else { b"ACGT" };
                    let t: Vec<u8> = (0..tlen)
                        .map(|_| alphabet[rnd(alphabet.len() as u64) as usize])
                        .collect();
                    let anchor_right = rnd(2) == 0;
                    let mut q: Vec<u8> = (0..qlen)
                        .map(|_| alphabet[rnd(alphabet.len() as u64) as usize])
                        .collect();
                    if rnd(3) != 0 {
                        // mostly the reference, with errors toward the free end
                        let n = qlen.min(tlen);
                        for i in 0..n {
                            let (qi, ti) = if anchor_right {
                                (qlen - 1 - i, tlen - 1 - i)
                            } else {
                                (i, i)
                            };
                            if rnd(qlen as u64 + 1) as usize > i / 2 {
                                q[qi] = t[ti];
                            }
                        }
                    }
                    moot += usize::from(clip_is_moot(&q, &t, &cfg, anchor_right));
                    let dp = ksw2_flank_extend(&q, &t, &cfg, anchor_right);
                    for need in [
                        NO_FLOOR,
                        dp - 7,
                        dp - 1,
                        dp,
                        dp + 1,
                        dp + 3,
                        -1,
                        0,
                        1,
                        f - 1,
                        f,
                        f + 1,
                    ] {
                        let got = cached_flank_score(&q, &t, &cfg, anchor_right, need);
                        if dp >= need {
                            assert_eq!(got, dp, "need {need} {q:?} {t:?} {anchor_right} {cfg:?}");
                        } else {
                            assert!(
                                got < need,
                                "need {need} got {got} dp {dp} {q:?} {t:?} {cfg:?}"
                            );
                        }
                    }
                }
            }
        }
        assert!(moot > 65_000, "{moot}");
    }

    /// Soft-clipping reads more of the DP than the shortcuts can stand in for.
    #[test]
    fn flank_shortcut_stays_out_of_soft_clipping() {
        let (q, t) = (b"ACGTACGT", b"ACGTACGTACGTACGT");
        for cfg in [
            AlignConfig {
                softclip: true,
                ..AlignConfig::default()
            },
            AlignConfig {
                softclip_overhangs: true,
                ..AlignConfig::default()
            },
        ] {
            match flank_shortcut(q, t, &cfg, false, NO_FLOOR) {
                FlankShortcut::Target(_, k, _) => assert_eq!(k, t),
                FlankShortcut::Below => panic!("below under soft-clipping"),
                FlankShortcut::Score(_) => panic!("settled under soft-clipping"),
            }
        }
    }
    use crate::mem::Mem;

    #[test]
    /// A read hanging off a transcript end must be soft-clipped rather than scored
    /// as mismatches, or a legitimate placement at a boundary would be rejected.
    fn flank_softclip_recovers_read_overhang() {
        // Read flank (10 b) matches the reference flank (5 b) then overhangs the
        // end. Without soft-clipping the full read must align (mqe); with overhang
        // / full soft-clipping the 5 matched bases score (mte) and the overhang is
        // clipped, so the score is no worse and reflects the matched prefix.
        let qf = b"ACGTACGTAC";
        let tf = b"ACGTA";
        let none = AlignConfig::default();
        let overhang = AlignConfig {
            softclip_overhangs: true,
            ..AlignConfig::default()
        };
        let full = AlignConfig {
            softclip: true,
            ..AlignConfig::default()
        };
        let s_none = ksw2_flank_extend(qf, tf, &none, false);
        let s_oh = ksw2_flank_extend(qf, tf, &overhang, false);
        let s_full = ksw2_flank_extend(qf, tf, &full, false);
        // overhang recovers the 5 matched bases (mte = 5 * match_score = 10)
        assert_eq!(s_oh, 10, "overhang flank should score the matched prefix");
        assert!(s_oh >= s_none, "overhang {s_oh} >= none {s_none}");
        assert!(s_full >= 0, "full soft-clip never negative: {s_full}");
        assert!(s_full >= s_oh, "full {s_full} >= overhang {s_oh}");

        // The MEM ends exactly at the transcript end, so the reference flank is
        // empty and the whole read flank overhangs (e.g. a miRNA 3' tail).
        let tail = b"AAAA";
        assert!(ksw2_flank_extend(tail, b"", &none, false) < 0);
        assert_eq!(ksw2_flank_extend(tail, b"", &overhang, false), 0);
        assert_eq!(ksw2_flank_extend(tail, b"", &full, true), 0);
    }

    fn gen_seq(n: usize, seed: u64) -> Vec<u8> {
        const B: [u8; 4] = *b"ACGT";
        let mut x = seed;
        let mut s = Vec::with_capacity(n);
        for _ in 0..n {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s.push(B[((x >> 33) & 3) as usize]);
        }
        s
    }

    /// A forward chain whose single MEM places read offset 0 at ref `r0`.
    fn fw_chain(r0: i32, len: i32) -> MemChain {
        MemChain::new(vec![Mem::new(0, r0, len)], len as f32, true)
    }

    #[test]
    /// A dovetailed mate's read-through bases are clipped from scoring: the read
    /// is 80 insert bases plus 30 adapter bases. Unclipped, the adapter costs it
    /// validity; with the 30 bases clipped on the right (forward mate) it scores
    /// exactly a perfect 80-base alignment and is judged against the threshold
    /// for 80 bases. The same holds for a reverse-strand mate clipped on the
    /// left, and in full-length mode; MEMs reaching into the clip are cut back.
    fn clipped_read_through_scores_only_insert_bases() {
        let reference = gen_seq(400, 11);
        let adapter = gen_seq(30, 0xADA);
        let mut read = reference[100..180].to_vec();
        read.extend_from_slice(&adapter);
        // A MEM over the whole insert and one into the adapter: the second is
        // spurious and lies wholly in the clip.
        let chain = MemChain::new(vec![Mem::new(0, 100, 80)], 80.0, true);
        for full in [false, true] {
            let cfg = AlignConfig {
                full_length_alignment: full,
                ..Default::default()
            };
            let unclipped = align_chain(&read, &reference, &chain, &cfg).unwrap();
            assert!(!unclipped.valid, "full={full} {unclipped:?}");
            let a =
                align_chain_clipped_view(&read, RefView::Bytes(&reference), &chain, &cfg, (0, 30))
                    .unwrap();
            assert_eq!(a.score, perfect_score(80, &cfg), "full={full}");
            assert!(a.valid);
        }
        // Reverse-strand mate: the query is the read's reverse complement in
        // reference order, and its read-through lies on the left.
        let mut rc_query = adapter.clone();
        rc_query.extend_from_slice(&reference[100..180]);
        let rc_read = revcomp(&rc_query);
        let chain = MemChain::new(vec![Mem::new(25, 95, 85)], 85.0, false);
        let cfg = AlignConfig::default();
        let a =
            align_chain_clipped_view(&rc_read, RefView::Bytes(&reference), &chain, &cfg, (30, 0))
                .unwrap();
        assert_eq!(a.score, perfect_score(80, &cfg));
        // Clipping everything leaves nothing to align.
        assert!(align_chain_clipped_view(
            &read,
            RefView::Bytes(&reference),
            &chain,
            &cfg,
            (60, 50)
        )
        .is_none());
        // MEMs are cut to the kept interval and shifted.
        let cut = clip_mems(&[Mem::new(0, 100, 80), Mem::new(85, 190, 20)], 0, 80);
        assert_eq!(
            cut.iter()
                .map(|m| (m.read_start, m.ref_start, m.len))
                .collect::<Vec<_>>(),
            [(0, 100, 80)]
        );
        let cut = clip_mems(&[Mem::new(25, 95, 85)], 30, 110);
        assert_eq!(
            cut.iter()
                .map(|m| (m.read_start, m.ref_start, m.len))
                .collect::<Vec<_>>(),
            [(0, 100, 80)]
        );
    }

    #[test]
    /// A read identical to its reference window must reach exactly the perfect
    /// score, which is the denominator every acceptance threshold is relative to.
    fn exact_match_scores_perfect() {
        let reference = gen_seq(300, 7);
        let read = &reference[50..130]; // 80 bp exact
        let chain = fw_chain(50, 31);
        let cfg = AlignConfig::default();
        let aln = align_chain(read, &reference, &chain, &cfg).unwrap();
        assert_eq!(aln.score, perfect_score(read.len(), &cfg));
        assert!(aln.valid);
    }

    #[test]
    /// The cheap anchored alignment and the full one must agree on an easy read;
    /// the anchored path is an optimization, not a different answer.
    fn anchored_and_full_agree_on_clean_read() {
        let reference = gen_seq(300, 71);
        let read = &reference[50..130];
        let chain = fw_chain(50, 31);
        let anchored = AlignConfig::default(); // full_length_alignment = false
        let full = AlignConfig {
            full_length_alignment: true,
            ..AlignConfig::default()
        };
        let a = align_chain(read, &reference, &chain, &anchored).unwrap();
        let f = align_chain(read, &reference, &chain, &full).unwrap();
        assert_eq!(a.score, perfect_score(read.len(), &anchored));
        assert_eq!(a.score, f.score);
    }

    #[test]
    /// A deletion must cost something, or a stitched-together alignment would
    /// score as well as a contiguous one.
    fn read_overlap_with_reference_gap_penalizes_deletion() {
        // Divergent-paralog geometry (read ERR/sim mate vs a partial paralog):
        // two exact MEMs that overlap by 1 base in the read but are separated by a
        // 60 bp REFERENCE gap (different diagonals) — a large deletion. The pre-fix
        // overlap branch absorbed this as a 1-base overlap (a perfect 152) and
        // over-credited the placement past the score threshold; the residual gap DP
        // must charge the deletion so the divergent placement is rejected.
        let cfg = AlignConfig::default();
        let query = gen_seq(76, 3);
        let reference = gen_seq(400, 9);
        let mems = vec![Mem::new(0, 198, 43), Mem::new(42, 301, 34)];
        let score = anchored_align_score(&query, &reference, &mems, &cfg);
        let m = cfg.match_score as i32;
        // 43*2 + 34*2 - 1bp read overlap, minus a 61 bp deletion gap (open + 61*ext).
        let gap = cfg.gap_open_pen as i32 + 61 * cfg.gap_extend_pen as i32;
        let expected = (43 + 34 - 1) * m - gap; // 152 - 128 = 24
        assert_eq!(score, expected);
        assert!(
            score < min_accepted_score(query.len(), &cfg),
            "divergent placement must be rejected (score {score})"
        );
    }

    #[test]
    /// A chain whose anchors are separated by an exactly-matching stretch should
    /// score as one clean alignment.
    fn anchored_scores_two_mem_chain_with_exact_gap() {
        // read exactly matches ref[100..160]; two MEMs with an exact gap between.
        let reference = gen_seq(400, 73);
        let read = reference[100..160].to_vec();
        let chain = MemChain::new(
            vec![Mem::new(0, 100, 25), Mem::new(30, 130, 30)],
            55.0,
            true,
        );
        let cfg = AlignConfig::default();
        let a = align_chain(&read, &reference, &chain, &cfg).unwrap();
        assert_eq!(a.score, perfect_score(read.len(), &cfg), "got {}", a.score);
        assert!(a.valid);
    }

    #[test]
    /// Anchors on different diagonals imply an indel between them, which must be
    /// charged for.
    fn overlapping_mems_on_shifted_diagonals_incur_gap_penalty() {
        // Two MEMs that overlap by 1 base in the read but by 4 in the reference
        // (diagonals 3 apart) — a hidden 3 bp indel. This is the exact geometry
        // observed for ERR188044.600028 vs ENST00000677249.1. Pre-fix the
        // overlap branch scored it as a plain overlap (sum*match - max_overlap),
        // silently absorbing the indel and inflating the score; now the residual
        // is DP-aligned and the diagonal jump costs an affine gap.
        let cfg = AlignConfig::default();
        let query = gen_seq(76, 5);
        let reference = gen_seq(900, 9);
        // mem0: read[0..45]@ref790 (diag 745); mem1: read[44..76]@ref831 (diag 787).
        // read_ov = 45-44 = 1 ; ref_ov = (790+45)-831 = 4  -> implied 3 bp indel.
        let mems = vec![Mem::new(0, 790, 45), Mem::new(44, 831, 32)];
        let m = cfg.match_score as i32;
        let score = anchored_align_score(&query, &reference, &mems, &cfg);
        // Old (buggy) behavior absorbed the indel as a 4-base overlap only:
        let absorbed = (45 + 32) * m - 4 * m; // = 146
                                              // Fixed: 73 matched bases minus a 3 bp affine gap (open + 3*extend).
        let gap = cfg.gap_open_pen as i32 + 3 * cfg.gap_extend_pen as i32;
        let expected = (45 + 32 - 4) * m - gap; // 146 - 12 = 134
        assert_eq!(score, expected, "expected indel-penalized score");
        assert!(
            score < absorbed,
            "indel was not penalized: {score} >= {absorbed}"
        );
    }

    #[test]
    /// One sequencing error must lower the score without disqualifying the read —
    /// the whole point of a fractional threshold rather than requiring perfection.
    fn single_mismatch_reduces_score_but_stays_valid() {
        let reference = gen_seq(300, 11);
        let mut read = reference[50..130].to_vec();
        // flip one base in the middle to a different base
        let mid = read.len() / 2;
        read[mid] = if read[mid] == b'A' { b'C' } else { b'A' };
        let cfg = AlignConfig::default();
        let aln = align_chain(&read, &reference, &fw_chain(50, 31), &cfg).unwrap();
        let perfect = perfect_score(read.len(), &cfg);
        assert!(
            aln.score < perfect,
            "score {} should be < {perfect}",
            aln.score
        );
        // one mismatch: (len-1)*match + (-mismatch)
        let expected = (read.len() as i32 - 1) * cfg.match_score as i32 - cfg.mismatch_pen as i32;
        assert_eq!(aln.score, expected);
        assert!(aln.valid);
    }

    #[test]
    /// A read from the opposite strand must align just as well once transformed
    /// into the reference's frame.
    fn reverse_complement_read_aligns_in_fw_frame() {
        let reference = gen_seq(300, 13);
        let window = &reference[50..130];
        let rc_read = revcomp(window); // the read is the RC of the ref window
        let chain = MemChain::new(vec![Mem::new(0, 50, 31)], 31.0, false);
        let cfg = AlignConfig::default();
        let aln = align_chain(&rc_read, &reference, &chain, &cfg).unwrap();
        // wrapper revcomps the read back to the forward window -> perfect match
        assert_eq!(aln.score, perfect_score(rc_read.len(), &cfg));
        assert!(aln.valid);
    }

    #[test]
    /// The rejection case: a read that did not come from here must fail the
    /// threshold, which is what makes the alignment check worth doing.
    fn unrelated_sequence_is_invalid() {
        let reference = gen_seq(300, 17);
        let foreign = gen_seq(80, 999); // unrelated
        let cfg = AlignConfig::default();
        let aln = align_chain(&foreign, &reference, &fw_chain(50, 31), &cfg).unwrap();
        assert!(
            !aln.valid,
            "unrelated read should not validate (score {})",
            aln.score
        );
    }

    #[test]
    /// Window-fitting must locate the read within the window rather than assuming
    /// it starts at the window's edge.
    fn fitting_window_places_read_in_middle() {
        // Read exactly matches window[40..120]; free ref-start must find it and
        // report the read's end column (120) with a perfect score.
        let window = gen_seq(200, 91);
        let read = window[40..120].to_vec();
        let cfg = AlignConfig::default();
        let a = align_in_window(&read, &window, &cfg).unwrap();
        assert_eq!(
            a.score,
            perfect_score(read.len(), &cfg),
            "score {}",
            a.score
        );
        assert!(a.valid);
        assert_eq!(a.end_col, 120, "end_col {}", a.end_col);
    }

    #[test]
    /// Lowercase (soft-masked) read bases match their uppercase reference: the
    /// forward-strand orphan partner is passed in as read from the FASTQ.
    fn fitting_window_ignores_case() {
        let window = gen_seq(200, 91);
        let read = window[40..120].to_ascii_lowercase();
        let cfg = AlignConfig::default();
        let a = align_in_window(&read, &window, &cfg).unwrap();
        assert_eq!(a.score, perfect_score(read.len(), &cfg));
        assert!(a.valid);
        assert_eq!(a.end_col, 120);
    }

    #[test]
    /// Same, with a sequencing error present.
    fn fitting_window_one_mismatch() {
        let window = gen_seq(200, 92);
        let mut read = window[40..120].to_vec();
        let mid = read.len() / 2;
        read[mid] = if read[mid] == b'A' { b'C' } else { b'A' };
        let cfg = AlignConfig::default();
        let a = align_in_window(&read, &window, &cfg).unwrap();
        let expected = (read.len() as i32 - 1) * cfg.match_score as i32 - cfg.mismatch_pen as i32;
        assert_eq!(a.score, expected, "score {}", a.score);
        assert!(a.valid);
        assert_eq!(a.end_col, 120);
    }

    #[test]
    /// And it must still reject a read that does not belong in the window.
    fn fitting_window_rejects_unrelated() {
        let window = gen_seq(200, 93);
        let foreign = gen_seq(80, 54321);
        let cfg = AlignConfig::default();
        let a = align_in_window(&foreign, &window, &cfg).unwrap();
        assert!(
            !a.valid,
            "unrelated read should not validate (score {})",
            a.score
        );
    }

    /// The vector reference-gap pass (SSE4.1 or NEON, where the target has
    /// one) must give the scalar pass's scores and running maximum on every
    /// row shape: no whole chunk, chunks with tails of 0-3 columns, maxima
    /// carried across chunks, `NEG` cells and both gap penalties.
    #[test]
    fn gap_pass_matches_scalar() {
        const NEG: i32 = i32::MIN / 4;
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        let mut rnd = move |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let (mut vector, mut chunked) = (0, 0);
        for &(go, ge) in &[(6, 2), (5, 1), (2, 2), (3, 1), (30, 7), (6, 0)] {
            for _ in 0..20_000 {
                let len = rnd(41) as usize;
                let first = 1 + rnd(1100) as i32;
                let row: Vec<i32> = (0..len)
                    .map(|_| match rnd(8) {
                        // dead cells, as the DP leaves them
                        0 => NEG - rnd(40) as i32,
                        // a spike whose gap carries into later chunks
                        1 => 200 + rnd(400) as i32,
                        _ => rnd(600) as i32 - 400,
                    })
                    .collect();
                let mut want = row.clone();
                let want_run = gap_pass_scalar(&mut want, first, go, ge, NEG);
                let mut got = row.clone();
                let got_run = gap_pass(&mut got, first, go, ge);
                assert_eq!(
                    (got, got_run),
                    (want, want_run),
                    "row {row:?} first {first} go {go} ge {ge}"
                );
                // and the vector part on its own against the scalar pass over
                // the same columns
                let mut part = row.clone();
                let (run, rest) = gap_scan4(&mut part, first, go, ge);
                let done = (rest - first) as usize;
                let mut want = row[..done].to_vec();
                assert_eq!(run, gap_pass_scalar(&mut want, first, go, ge, NEG));
                assert_eq!(part[..done], want[..]);
                assert_eq!(part[done..], row[done..]);
                if done > 0 {
                    vector += 1;
                    chunked += (done > 4) as usize;
                }
            }
        }
        if cfg!(any(
            all(target_arch = "x86_64", target_feature = "sse4.1"),
            all(target_arch = "aarch64", target_feature = "neon")
        )) {
            assert!(vector > 50_000 && chunked > 40_000, "{vector} {chunked}");
        }
    }

    /// `find_in_window` must report exactly the placements `align_in_window`
    /// accepts, with the same score and end column, and nothing else: over
    /// reads placed in, across the ends of, and away from their window, with
    /// substitutions, indels, `N`s, soft-masking, low complexity and repeats,
    /// under several scoring schemes (including ones its shortcuts decline).
    #[test]
    fn find_in_window_matches_align_in_window() {
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = move |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let mut scratch = WindowScratch::default();
        let (mut valid, mut total) = (0, 0);
        for &(ma, mp, go, ge, frac) in &[
            (2i8, 4i8, 6i8, 2i8, 0.65f32),
            (2, 4, 6, 2, 0.3),
            (2, 4, 6, 2, 0.9),
            (1, 3, 5, 1, 0.65),
            (2, 2, 3, 1, 0.5),
            (3, 2, 2, 3, 0.65), // go < ge: falls back to the plain DP
            (2, 4, 6, 0, 0.65), // ge = 0: likewise
        ] {
            let cfg = AlignConfig {
                match_score: ma,
                mismatch_pen: mp,
                gap_open_pen: go,
                gap_extend_pen: ge,
                min_score_fraction: frac,
                ..AlignConfig::default()
            };
            for _ in 0..1500 {
                let wlen = 1 + rnd(400) as usize;
                let mut window: Vec<u8> = match rnd(6) {
                    // low complexity: few distinct bases, or a short repeat
                    0 => (0..wlen).map(|_| b"AAAC"[rnd(4) as usize]).collect(),
                    1 => {
                        let unit = gen_seq(1 + rnd(12) as usize, rnd(1 << 30));
                        unit.iter().cycle().take(wlen).copied().collect()
                    }
                    _ => gen_seq(wlen, rnd(1 << 30)),
                };
                if rnd(5) == 0 {
                    let at = rnd(wlen as u64) as usize;
                    window[at] = b'N';
                }
                let qlen = 1 + rnd(160) as usize;
                // where the read comes from: inside the window, overhanging
                // either end, or unrelated
                let mut read: Vec<u8> = if rnd(6) == 0 {
                    gen_seq(qlen, rnd(1 << 30))
                } else {
                    let start = rnd(wlen as u64 + qlen as u64) as i64 - qlen as i64 / 2;
                    (0..qlen as i64)
                        .map(|k| {
                            let p = start + k;
                            if p >= 0 && (p as usize) < wlen {
                                window[p as usize]
                            } else {
                                b"ACGT"[rnd(4) as usize]
                            }
                        })
                        .collect()
                };
                for _ in 0..rnd(8) {
                    if read.is_empty() {
                        break;
                    }
                    let at = rnd(read.len() as u64) as usize;
                    match rnd(4) {
                        0 => read[at] = b"ACGTN"[rnd(5) as usize],
                        1 => {
                            for _ in 0..1 + rnd(6) {
                                read.insert(at, b"ACGT"[rnd(4) as usize]);
                            }
                        }
                        2 => {
                            let k = (1 + rnd(6) as usize).min(read.len() - at);
                            read.drain(at..at + k);
                        }
                        _ => read[at] = read[at].to_ascii_lowercase(),
                    }
                }
                let want = align_in_window(&read, &window, &cfg);
                let got = find_in_window(&read, &window, &cfg, &mut scratch);
                total += 1;
                match (want, got) {
                    (Some(w), Some(g)) if w.valid => {
                        valid += 1;
                        assert_eq!(
                            (w.score, w.end_col),
                            (g.score, g.end_col),
                            "read {:?} window {:?}",
                            String::from_utf8_lossy(&read),
                            String::from_utf8_lossy(&window)
                        );
                        assert!(g.valid);
                    }
                    (w, None) => assert!(
                        !w.is_some_and(|w| w.valid),
                        "missed: read {:?} window {:?}",
                        String::from_utf8_lossy(&read),
                        String::from_utf8_lossy(&window)
                    ),
                    (w, Some(g)) => panic!(
                        "invalid placement reported: {w:?} vs {g:?}, read {:?} window {:?}",
                        String::from_utf8_lossy(&read),
                        String::from_utf8_lossy(&window)
                    ),
                }
            }
        }
        // the cases must exercise both outcomes
        assert!(
            valid > total / 5 && valid < total * 4 / 5,
            "{valid} of {total} valid"
        );
    }

    #[test]
    /// A short indel must fall inside the alignment band; too narrow a band would
    /// silently miss legitimate alignments.
    fn small_deletion_in_read_handled_by_band() {
        // Read equals ref window with a 2bp deletion in the middle.
        let reference = gen_seq(400, 23);
        let win = &reference[100..200];
        let mut read = Vec::new();
        read.extend_from_slice(&win[..50]);
        read.extend_from_slice(&win[52..]); // drop 2 bases
        let cfg = AlignConfig::default();
        let aln = align_chain(&read, &reference, &fw_chain(100, 31), &cfg).unwrap();
        // a 2bp gap: most bases still match, should remain valid
        assert!(
            aln.valid,
            "score {} should validate a 2bp deletion",
            aln.score
        );
        assert!(aln.score < perfect_score(read.len(), &cfg));
    }

    /// All three DP kinds must stay distinct for the same bytes. Previously the
    /// kind was smuggled into the key as a trailing marker byte on the query —
    /// nothing for a gap, `0` or `1` for the two flank orientations — which
    /// separated them only because no ACGT base equals `0x00` or `0x01`. That is
    /// an unasserted assumption about read content standing between two
    /// different DPs and a silently wrong score.
    #[test]
    fn every_dp_kind_is_distinct_for_the_same_bytes() {
        use GapKind::*;
        let kinds = [Gap, FlankLeftAnchored, FlankRightAnchored];
        let (q, t) = (b"ACGTACGT".as_slice(), b"ACGTACGTAC".as_slice());

        let mut c = GapCache::default();
        for (i, &k) in kinds.iter().enumerate() {
            c.insert(k, q, t, -(i as i32) - 1);
        }
        for (i, &k) in kinds.iter().enumerate() {
            assert_eq!(
                c.get(k, q, t),
                Some(-(i as i32) - 1),
                "kind {i} read back another kind's score for identical bytes"
            );
        }

        // And a kind that was never inserted must miss rather than borrow one.
        let mut c = GapCache::default();
        c.insert(Gap, q, t, -3);
        assert_eq!(c.get(FlankLeftAnchored, q, t), None);
        assert_eq!(c.get(FlankRightAnchored, q, t), None);
    }

    /// The entry stores query and target concatenated, so the split point is
    /// part of the key too: the same bytes divided differently are a different
    /// DP. `eq` compares `qlen`, and this is what says so.
    #[test]
    fn the_query_target_split_is_part_of_the_key() {
        let mut c = GapCache::default();
        c.insert(GapKind::Gap, b"AC", b"GTA", -1);
        assert_eq!(c.get(GapKind::Gap, b"AC", b"GTA"), Some(-1));
        assert_eq!(
            c.get(GapKind::Gap, b"ACG", b"TA"),
            None,
            "same concatenation, different split — must not alias"
        );
        assert_eq!(c.get(GapKind::Gap, b"A", b"CGTA"), None);
    }

    /// Entries must survive the table growing. The rehash closure has to derive
    /// each entry's hash from *its own* bytes; deriving it from the key being
    /// inserted would leave older entries stored under a hash no probe computes,
    /// so they would never be found again — a cache that silently stops caching.
    #[test]
    fn entries_survive_rehashing_on_growth() {
        let mut c = GapCache::default();
        let n = 4_096usize;
        for i in 0..n {
            let q = format!("Q{i}");
            let t = format!("T{i}");
            c.insert(GapKind::Gap, q.as_bytes(), t.as_bytes(), i as i32);
        }
        for i in 0..n {
            let q = format!("Q{i}");
            let t = format!("T{i}");
            assert_eq!(
                c.get(GapKind::Gap, q.as_bytes(), t.as_bytes()),
                Some(i as i32),
                "entry {i} was lost across growth"
            );
        }
    }

    /// The cap bounds per-thread memory by clearing wholesale rather than
    /// evicting, so the entry that trips it survives and the rest do not.
    #[test]
    fn reaching_the_cap_clears_the_table() {
        let mut c = GapCache::default();
        for i in 0..GAP_CACHE_CAP {
            let q = format!("q{i}");
            c.insert(GapKind::Gap, q.as_bytes(), b"t", i as i32);
        }
        assert_eq!(c.get(GapKind::Gap, b"q0", b"t"), Some(0));
        c.insert(GapKind::Gap, b"trip", b"t", -7);
        assert_eq!(c.get(GapKind::Gap, b"q0", b"t"), None, "cap should clear");
        assert_eq!(c.get(GapKind::Gap, b"trip", b"t"), Some(-7));
    }
}
