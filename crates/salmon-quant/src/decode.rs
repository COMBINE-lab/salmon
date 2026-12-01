//! Adaptive division of `-p` between gzip decoding and mapping.
//!
//! `-p` names execution slots, not mapping threads. Some of them have to inflate
//! the input before any of them can map it, and the right split depends on the
//! compression ratio, on how much work each fragment costs, and on the machine —
//! none of which are known before the run starts, and the second of which
//! differs by almost an order of magnitude between salmon's two mapping modes.
//!
//! Rather than guess, this wires up piscem's [`thread_broker`]: both sides
//! report the thread-nanoseconds they spend, and the controller solves
//!
//! ```text
//! d* = N · busy_producer / (busy_producer + busy_consumer)
//! ```
//!
//! for the number of decode slots. See `piscem-rs/crates/thread-broker/README.md`
//! for why it solves rather than hill-climbs (the starvation signal is one-sided,
//! so a climber walks to the end of the budget).
//!
//! # Engagement is a separate, earlier question
//!
//! Whether to run the parallel decoder *at all* is decided before any of that,
//! by [`EngagementPolicy`], and it is not free to get wrong. The serial decoder
//! inflates inline on the mapping threads, so it is work-conserving — a thread
//! that has just inflated a batch goes straight on to map it and is never idle.
//! A dedicated decode slot can only decode. Serial therefore gives `F` inflate
//! streams for free (`F` = gzip inputs) while parallel gives `d` but *takes* `d`
//! mapping threads, so parallel pays exactly when `d > F`.
//!
//! Substituting the solved `d*` gives the rule this module implements:
//!
//! ```text
//! d* > F   <=>   N > F · (1 + C/P)
//! ```
//!
//! so `min_threads_per_stream = 1 + C/P` — it scales linearly with consumer cost
//! per fragment. **This is why salmon cannot simply inherit piscem's 8.** That 8
//! encodes `C/P = 7` for piscem's sketch-like mapping; selective alignment does
//! substantially more work per fragment, which raises `C`, lowers the producer's
//! cost share, and pushes the threshold up. See [`THRESHOLDS`]
//! for what was measured.

use std::sync::Arc;

use anyhow::{Context, Result};
use thread_broker::{BusyMeter, Consumer, EngagementPolicy, ResizeError, Work};

/// How the engagement threshold varies across salmon's mapping configurations.
///
/// `min_threads_per_stream = 1 + C/P`, so every configuration that changes the
/// per-fragment consumer cost `C` moves the threshold, while `P` — inflating the
/// same bytes — stays put. Two knobs do that, giving four cells:
///
/// * **selective alignment vs sketch.** SA extends and scores alignments per
///   candidate; sketch does not. SA has the larger `C`, so it engages later.
/// * **paired vs single-end.** A paired library's mapping pass takes the cheap
///   `record_discrete` (an integer FLD / format tally). The cells were measured
///   when single-end and the removed one-pass `--online` path both did more
///   per-fragment work (online inference, eq-class assembly, bias collection,
///   prefix library-type detection); the `*_deterministic` cells are the paired
///   mapping pass. They lower `C` in *both* modes, so they engage *earlier*.
///
/// The ordering is therefore
/// `sa < sa+deterministic` is **false**; it is
/// `sa+deterministic < sa` and `sketch+deterministic < sketch`, with both
/// sketch cells below their SA counterparts.
///
/// Single-end input gets the non-`_deterministic` cells (the flag passed to
/// [`default_engagement_policy`] is `is_paired()`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Thresholds {
    pub sketch: usize,
    pub sketch_deterministic: usize,
    pub selective_alignment: usize,
    pub selective_alignment_deterministic: usize,
}

/// Measured on 26.1 M paired human RNA-seq fragments against a 238 k-transcript
/// index. Two kinds of evidence, which is one more than any of these numbers
/// had before:
///
/// **Cost shares** (broker's solved `producer_cost_share`; threshold ≈ `1/share`)
/// give the scale, and **ground-truth wall clocks** (serial vs parallel per
/// cell) bracket the crossover the threshold exists to predict:
///
/// | cell | threshold | ground truth at `-p 64` | at `-p 128` |
/// |---|---|---|---|
/// | sketch | **10** | tie | parallel wins 11 % |
/// | sketch + det | **9** | tie | — |
/// | selective alignment | **50** | serial wins 12 % | parallel wins 7 % |
/// | SA + det | **50** | tie | — |
///
/// * **SA's crossover is bracketed**: serial wins at 64, parallel at 128, so
///   the true threshold is in (32, 64] per stream and 50 makes the correct
///   decision at both measured budgets. Two triangulated alternatives (24 from
///   a CPU ratio, 29 from an integrated-busy ratio anchored on sketch) would
///   have engaged at `-p` 48–58 and taken the measured 12 % regression — the
///   busy-ratio arithmetic underestimates this threshold because it omits
///   costs that do not scale with slots, such as the serialized reader fill.
///   Trust the bracket over the arithmetic.
/// * **`--deterministic` was resolved by the integrated busy totals** (`P` is
///   constant at ~26 s across every cell, so consumer busy is directly
///   comparable): it removes ~58 % of sketch's per-fragment cost (558 s →
///   236 s) and ~2 % of SA's (1870 s → 1838 s) — alignment dominates SA, so
///   its constants stay equal rather than pretending to a gap two wall-clock
///   ties cannot support.
/// * Thresholds round down from `1/share` where measurement allows, because
///   the measured asymmetry favours engaging: in piscem's grid, missing the
///   parallel decoder cost up to 4.2×, engaging it needlessly 8–28 %. For
///   sketch that choice is doubly safe: engaging early was a wall-clock *tie*
///   here, not a cost.
pub const THRESHOLDS: Thresholds = Thresholds {
    sketch: 10,
    sketch_deterministic: 9,
    selective_alignment: 50,
    selective_alignment_deterministic: 50,
};

/// The engagement policy salmon defaults to for a given configuration.
///
/// Public so the tests and any harness assert against the same values the
/// binary uses, rather than restating them.
pub fn default_engagement_policy(sketch: bool, deterministic: bool) -> EngagementPolicy {
    let t = THRESHOLDS;
    EngagementPolicy {
        min_threads_per_stream: match (sketch, deterministic) {
            (true, false) => t.sketch,
            (true, true) => t.sketch_deterministic,
            (false, false) => t.selective_alignment,
            (false, true) => t.selective_alignment_deterministic,
        },
    }
}

/// Resolve the engagement policy for a run.
///
/// A policy file, when given, wins outright — including over the per-mode
/// default, since the whole reason to write one is that the measured default
/// does not suit your data. Absent a file, the mode picks the default.
///
/// Reuses piscem's `ThreadPolicy` rather than defining a parallel format, so a
/// file written for one tool means the same thing to the other, and an unknown
/// field is a hard error in both rather than a silent no-op.
pub fn engagement_policy(
    sketch: bool,
    deterministic: bool,
    policy_file: Option<&std::path::Path>,
) -> Result<EngagementPolicy> {
    match policy_file {
        Some(path) => Ok(piscem_rs::io::policy::ThreadPolicy::load(Some(path))?.parallel_decode),
        None => Ok(default_engagement_policy(sketch, deterministic)),
    }
}

/// The mapping side of the broker: a resizable paraseq pool plus a busy meter.
///
/// Deliberately not piscem's `MappingConsumer`. That one is tied to piscem's
/// `MappingStats`, and all the broker actually needs is "how do I resize you"
/// and "how much thread-time have you spent working" — both of which salmon can
/// answer with its own types.
pub struct MappingConsumer {
    pool: paraseq::parallel::ThreadPool,
    busy: Arc<BusyMeter>,
}

impl MappingConsumer {
    pub fn new(pool: paraseq::parallel::ThreadPool, busy: Arc<BusyMeter>) -> Self {
        Self { pool, busy }
    }
}

impl Consumer for MappingConsumer {
    fn set_threads(&self, n: usize) -> Result<(), ResizeError> {
        self.pool.set_threads(n);
        Ok(())
    }

    /// Workers really running, which lags `set_threads` by up to a batch.
    ///
    /// `total_live()` rather than this pool's own share: `Collection` splits the
    /// pool across readers and the handle held here is the parent, whose share
    /// never runs anything. Reading its own `live()` would report zero for the
    /// whole run and make the consumer look 100% idle however hard it is working.
    fn live_threads(&self) -> usize {
        self.pool.total_live()
    }

    fn work(&self) -> Work {
        self.busy.work()
    }
}

/// A reader over one opened input, whatever decoder it ended up with.
pub type Input = paraseq::fastx::Reader<Box<dyn std::io::Read + Send>>;

/// Everything the mapping pass needs once the decode/map split is decided.
///
/// Owns the decoder pool for the run: dropping it would retire the decode
/// workers out from under readers still pulling from them.
pub struct MappingPlan {
    /// Opened inputs, in the order paraseq expects (paired mates adjacent).
    pub readers: Vec<Input>,
    /// The mapping pool — resizable, and what the broker actually acts on.
    pub map_pool: paraseq::parallel::ThreadPool,
    /// Where mapping threads report the time they spend mapping.
    pub busy: Arc<BusyMeter>,
    /// Advisory by construction: a broker failure records itself and is never
    /// allowed to fail the run or truncate its output. piscem learned this the
    /// hard way — an error propagating out after mapping finished unwound past
    /// the output finalisation and left a file that parsed but was empty.
    pub broker: piscem_rs::io::broker::AdvisoryBroker,
    pub map_threads: usize,
    pub decode_slots: usize,
    pub parallel: bool,
    _decode_pool: Option<rapidgzip_core::DecoderPool>,
}

/// Decide the decoder, size the budget, open every input, and arm the broker.
///
/// `groups` is one entry per fragment source: `[r1]` single-end, `[r1, r2]`
/// paired. Groups rather than a flat path list because paired `fill` reads both
/// mates together, so a group is the unit that can or cannot be decoded in
/// parallel — and because a non-seekable input among them must not cost the
/// regular files their parallel decoder.
pub fn plan(
    groups: &[Vec<std::path::PathBuf>],
    budget: usize,
    pref: piscem_rs::io::calibrate::DecoderPreference,
    policy: EngagementPolicy,
    ahead: bool,
) -> Result<MappingPlan> {
    let decision = piscem_rs::io::calibrate::choose_decoder(groups, budget, pref, policy);
    let num_files: usize = groups.iter().map(|g| g.len()).sum();
    let mut exec =
        piscem_rs::io::fastx::plan_thread_budget(budget, num_files, decision.parallel, pref)?;

    // Sized to the *entire* budget, not the expected split: `workers` is an
    // immutable maximum and a later grant above it would simply be refused,
    // leaving the broker's accounting silently diverged from reality.
    let decode_pool = if exec.parallel_gzip() {
        Some(
            rapidgzip_core::DecoderPool::builder()
                .workers(exec.effective_budget)
                .initial_worker_limit(exec.decode_slots)
                .build()
                .map_err(|e| anyhow::anyhow!("could not create decoder pool: {e}"))?,
        )
    } else {
        None
    };

    let mut readers = Vec::with_capacity(num_files);
    let mut handles = Vec::new();
    for (path, mate) in groups.iter().flat_map(|g| {
        g.iter().zip(if g.len() == 2 {
            ["-1", "-2"].as_slice()
        } else {
            ["-r"].as_slice()
        })
    }) {
        let opened = piscem_rs::io::fastx::open_input_pooled(
            path,
            decode_pool.as_ref(),
            exec.effective_budget,
        )
        .with_context(|| format!("opening {}", path.display()))?;
        handles.extend(opened.handle.clone());
        // piscem measured 4096 and 16384 as one throughput plateau; the smaller
        // end holds a quarter of the in-flight records (and their RAD chunk)
        // per mapping thread, which was most of the per-thread peak RSS.
        // A serially decoded stream inflates only inside `fill`, on whichever
        // mapping thread holds the reader; while every thread maps or waits on
        // the GPU, nobody inflates. A thread of its own keeps it inflating.
        // Only with the GPU lookup: on the CPU path the mapping threads keep
        // every core busy, and the extra threads only compete with them.
        let source = if ahead && opened.handle.is_none() {
            read_ahead(opened.reader)
        } else {
            opened.reader
        };
        let mut reader = paraseq::fastx::Reader::new_with_batch_size(source, 4096)
            .map_err(|e| anyhow::anyhow!("opening {}: {e}", path.display()))?;
        // A truncated or malformed record then names its file: with paired or
        // several inputs, the error alone would not say which one. A stream's
        // path (`/dev/fd/62` for `-2 <(curl ...)`) says little, so it also
        // carries the option it was given to.
        let name = if path.metadata().is_ok_and(|m| m.is_file()) {
            path.display().to_string()
        } else {
            format!("{} ({mate})", path.display())
        };
        reader.set_source_name(name);
        readers.push(reader);
    }

    // Inputs that turned out not to be parallel-decodable (not gzip, or not
    // seekable) produce no handle, so the plan is reconciled against what was
    // really opened rather than what was hoped for.
    exec.reconcile_parallel_decoders(handles.len());
    if exec.parallel_gzip() {
        if let Some(pool) = &decode_pool {
            pool.set_worker_limit(exec.decode_slots)
                .map_err(|e| anyhow::anyhow!("could not apply decoder execution plan: {e}"))?;
        }
    }

    let arity = groups.first().map(|g| g.len()).unwrap_or(1);
    let busy = Arc::new(BusyMeter::new());
    let map_pool = paraseq::parallel::ThreadPool::with_max(exec.map_threads, exec.effective_budget);
    let consumer_floor =
        piscem_rs::io::fastx::collection_share_floor(readers.len(), arity, exec.map_threads);

    let broker = match (&decode_pool, exec.adaptive()) {
        (Some(pool), true) => {
            match piscem_rs::io::broker::DecodeProducer::new(pool.clone(), handles.clone()) {
                Ok(producer) => {
                    let built = thread_broker::ThreadBroker::builder_with(
                        MappingConsumer::new(map_pool.clone(), Arc::clone(&busy)),
                        producer,
                        piscem_rs::io::fastx::broker_config_for_budget(exec.effective_budget),
                    )
                    .budget(exec.effective_budget)
                    .initial_producer_slots(exec.decode_slots)
                    .min_consumer_threads(consumer_floor)
                    .build()
                    .map_err(|e| anyhow::anyhow!("invalid thread broker configuration: {e}"))?;
                    piscem_rs::io::broker::AdvisoryBroker::start(
                        built,
                        exec.map_threads,
                        exec.decode_slots,
                    )
                }
                Err(error) => piscem_rs::io::broker::AdvisoryBroker::failed(
                    piscem_rs::io::broker::BrokerFailureStage::ProducerMeasurementStartup,
                    error,
                    exec.map_threads,
                    exec.decode_slots,
                ),
            }
        }
        _ => piscem_rs::io::broker::AdvisoryBroker::disabled(),
    };

    tracing::info!(
        requested_budget = exec.requested_budget,
        effective_budget = exec.effective_budget,
        mapping_threads = exec.map_threads,
        decode_slots = exec.decode_slots,
        parallel_decode = exec.parallel_gzip(),
        reason = ?decision.reason,
        "thread execution plan"
    );

    Ok(MappingPlan {
        readers,
        map_pool,
        busy,
        broker,
        map_threads: exec.map_threads,
        decode_slots: exec.decode_slots,
        parallel: exec.parallel_gzip(),
        _decode_pool: decode_pool,
    })
}

/// Reads `inner` on a thread of its own, a few MiB ahead of the consumer.
fn read_ahead(mut inner: Box<dyn std::io::Read + Send>) -> Box<dyn std::io::Read + Send> {
    const CHUNK: usize = 4 << 20;
    let (tx, rx) = std::sync::mpsc::sync_channel::<std::io::Result<Vec<u8>>>(4);
    // consumed chunks come back, so a run allocates (and zeroes) a handful
    // of them, not one per 4 MiB of input
    let (back, used) = std::sync::mpsc::channel::<Vec<u8>>();
    std::thread::spawn(move || loop {
        let mut buf = used.try_recv().unwrap_or_default();
        buf.resize(CHUNK, 0);
        let mut n = 0;
        while n < CHUNK {
            match inner.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
        buf.truncate(n);
        // A closed receiver (the run stopped early) ends the thread too.
        if n == 0 || tx.send(Ok(buf)).is_err() {
            return;
        }
    });
    Box::new(ReadAhead {
        rx,
        back,
        cur: Vec::new(),
        pos: 0,
    })
}

struct ReadAhead {
    rx: std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>,
    back: std::sync::mpsc::Sender<Vec<u8>>,
    cur: Vec<u8>,
    pos: usize,
}

impl std::io::Read for ReadAhead {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos == self.cur.len() {
            match self.rx.recv() {
                Ok(chunk) => {
                    let _ = self.back.send(std::mem::replace(&mut self.cur, chunk?));
                    self.pos = 0;
                }
                Err(_) => return Ok(0),
            }
        }
        let n = out.len().min(self.cur.len() - self.pos);
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn read_ahead_is_lossless() {
        let data: Vec<u8> = (0..10_000_003u32).map(|i| (i * 7 + i / 3) as u8).collect();
        let mut out = Vec::new();
        std::io::Read::read_to_end(
            &mut super::read_ahead(Box::new(std::io::Cursor::new(data.clone()))),
            &mut out,
        )
        .unwrap();
        assert_eq!(out, data);
    }

    use super::*;

    fn t(sketch: bool, det: bool) -> usize {
        default_engagement_policy(sketch, det).min_threads_per_stream
    }

    /// Only the *ordering* is asserted, because only the ordering follows from
    /// the mechanism. Three of the four magnitudes are still provisional, so
    /// pinning them here would be pinning a guess.
    #[test]
    fn thresholds_order_by_per_fragment_consumer_cost() {
        // More work per fragment => smaller producer cost share => engage later.
        assert!(
            t(false, false) > t(true, false),
            "selective alignment extends and scores alignments per candidate, so \
             it must engage later than sketch"
        );
        assert!(
            t(false, true) > t(true, true),
            "the SA-vs-sketch gap must survive --deterministic"
        );
        // Mechanism says <=; measurement could not resolve a strict gap, since
        // alignment scoring dominates SA's cost and --deterministic strips only
        // bookkeeping. Assert what is known, not what would be tidy.
        assert!(
            t(false, true) <= t(false, false),
            "--deterministic must not make selective alignment engage later"
        );
        // The paired mapping pass is the lightest per-fragment work, so it
        // must engage *earlier*.
        assert!(
            t(true, true) < t(true, false),
            "--deterministic lightens sketch, so its threshold must fall"
        );
    }

    /// Sketch inherits piscem's measured constant; drift here means the two
    /// projects have silently disagreed about the same measurement.
    /// Sketch is the one cell that has been measured on salmon's own workload:
    /// producer_cost_share = 0.1004 +/- 0.0056, so 1/share = 10. It deliberately
    /// does *not* track piscem's default of 8 -- inheriting that constant was an
    /// assumption, and measurement did not bear it out.
    #[test]
    fn sketch_uses_the_value_measured_for_salmon_not_piscem() {
        assert_eq!(t(true, false), 10);
        assert_ne!(
            t(true, false),
            EngagementPolicy::default().min_threads_per_stream,
            "measured on salmon's own workload; piscem's 8 was slightly optimistic"
        );
    }

    /// A budget below the threshold must not engage, and one at it must.
    #[test]
    fn the_threshold_is_per_gzip_input() {
        let p = default_engagement_policy(true, false);
        let n = p.min_threads_per_stream;
        assert!(
            !p.engages(n * 2 - 1, 2),
            "just below the threshold per stream"
        );
        assert!(p.engages(n * 2, 2), "exactly at the threshold per stream");
        assert!(
            !p.engages(1024, 0),
            "no gzip input: only ever costs threads"
        );
    }
}
