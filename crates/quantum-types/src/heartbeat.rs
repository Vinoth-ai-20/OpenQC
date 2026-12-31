//! Throttled stage heartbeats and progress reporting for long-running calculations.
//!
//! Every long stage emits a `start` line immediately, throttled `progress` lines
//! (at most once per 10 s and at 10% steps by default) with percent done and ETA,
//! and an `end` line with total elapsed time.

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, RwLock};
use std::time::Instant;

/// Structured heartbeat event delivered to the active sink (log writer + RPC `event.progress`).
#[derive(Debug, Clone, PartialEq)]
pub struct HeartbeatEvent {
    pub stage: String,
    /// `"start"`, `"progress"`, or `"end"`.
    pub phase: &'static str,
    pub done: u64,
    pub total: Option<u64>,
    pub fraction: Option<f64>,
    pub elapsed_secs: f64,
    pub eta_secs: Option<f64>,
    pub message: String,
}

pub type HeartbeatSink = Arc<dyn Fn(&HeartbeatEvent) + Send + Sync>;

static GLOBAL_SINK: RwLock<Option<HeartbeatSink>> = RwLock::new(None);
static ACTIVE_SCF_CYCLE: AtomicUsize = AtomicUsize::new(0);

/// Default minimum interval between consecutive progress heartbeats (seconds).
pub const DEFAULT_MIN_INTERVAL_SECS: f64 = 10.0;
/// Default minimum percent-complete step between consecutive progress heartbeats.
pub const DEFAULT_MIN_STEP_PCT: u64 = 10;

/// Install a process-wide heartbeat sink; restores the previous sink when dropped.
pub struct HeartbeatSinkGuard {
    prev: Option<HeartbeatSink>,
}

impl Drop for HeartbeatSinkGuard {
    fn drop(&mut self) {
        if let Ok(mut slot) = GLOBAL_SINK.write() {
            *slot = self.prev.take();
        }
    }
}

/// Set the active heartbeat sink and return a guard that restores the prior sink on drop.
#[must_use]
pub fn install_heartbeat_sink(sink: Option<HeartbeatSink>) -> HeartbeatSinkGuard {
    let prev = GLOBAL_SINK
        .write()
        .ok()
        .and_then(|mut slot| std::mem::replace(&mut *slot, sink));
    HeartbeatSinkGuard { prev }
}

/// Set the active SCF cycle context (`1` prints `"Cycle 1 in progress"` prefixes on sub-stages).
pub fn set_active_scf_cycle(cycle: usize) {
    ACTIVE_SCF_CYCLE.store(cycle, Ordering::Relaxed);
}

/// Clear the active SCF cycle context.
pub fn clear_active_scf_cycle() {
    ACTIVE_SCF_CYCLE.store(0, Ordering::Relaxed);
}

/// Current active SCF cycle (`0` means outside an SCF cycle).
#[must_use]
pub fn active_scf_cycle() -> usize {
    ACTIVE_SCF_CYCLE.load(Ordering::Relaxed)
}

/// Optional cycle limit from `OPENQC_STOP_AFTER_CYCLES` (for profiling/benchmarking).
/// Returns `Some(n)` when set to a positive integer `n`.
#[must_use]
pub fn stop_after_cycles_limit() -> Option<usize> {
    std::env::var("OPENQC_STOP_AFTER_CYCLES")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&n| n > 0)
}

/// Emit a heartbeat event directly to the currently installed sink, if any.
pub fn emit_heartbeat(event: &HeartbeatEvent) {
    if let Ok(slot) = GLOBAL_SINK.read()
        && let Some(ref sink) = *slot
    {
        sink(event);
    }
}

/// Format seconds as `HH:MM:SS` (never panics on NaN, Inf, or negative values).
#[must_use]
pub fn format_hms(secs: f64) -> String {
    let s = if secs.is_finite() && secs > 0.0 {
        secs.round() as u64
    } else {
        0
    };
    let h = s / 3600;
    let m = (s % 3600) / 60;
    let sec = s % 60;
    format!("{h:02}:{m:02}:{sec:02}")
}

/// Format a stage start line.
#[must_use]
pub fn format_stage_start(stage: &str, detail: &str) -> String {
    let cycle = active_scf_cycle();
    let prefix = if cycle == 1 {
        "Cycle 1 in progress | "
    } else {
        ""
    };
    if detail.is_empty() {
        format!("[Stage] {prefix}{stage} started")
    } else {
        format!("[Stage] {prefix}{stage} started ({detail})")
    }
}

/// Format a stage progress line with percent done, elapsed time, and ETA.
#[must_use]
pub fn format_stage_progress(
    stage: &str,
    done: u64,
    total: Option<u64>,
    elapsed_secs: f64,
    eta_secs: Option<f64>,
) -> String {
    let cycle = active_scf_cycle();
    let prefix = if cycle == 1 {
        "Cycle 1 in progress | "
    } else {
        ""
    };
    let eta_s = eta_secs.map_or_else(|| "n/a".into(), |e| format!("~{}", format_hms(e)));
    if let Some(tot) = total
        && tot > 0
    {
        let pct = ((done.min(tot) as f64 / tot as f64) * 100.0).round() as u64;
        format!(
            "[Stage] {prefix}{stage} | {pct}% ({done}/{tot}) | elapsed {} | ETA {eta_s}",
            format_hms(elapsed_secs)
        )
    } else {
        format!(
            "[Stage] {prefix}{stage} | {done} done | elapsed {} | ETA {eta_s}",
            format_hms(elapsed_secs)
        )
    }
}

/// Format a stage completion line with elapsed time.
#[must_use]
pub fn format_stage_end(stage: &str, elapsed_secs: f64, detail: &str) -> String {
    let cycle = active_scf_cycle();
    let prefix = if cycle == 1 {
        "Cycle 1 in progress | "
    } else {
        ""
    };
    if detail.is_empty() {
        format!("[Stage] {prefix}{stage} finished in {elapsed_secs:.2} s")
    } else {
        format!("[Stage] {prefix}{stage} finished in {elapsed_secs:.2} s ({detail})")
    }
}

/// Compute `(fraction, eta_secs)` safely without NaN/Inf/negative values.
#[must_use]
pub fn estimate_eta(
    done: u64,
    total: Option<u64>,
    elapsed_secs: f64,
) -> (Option<f64>, Option<f64>) {
    let Some(tot) = total else {
        return (None, None);
    };
    if tot == 0 {
        return (Some(1.0), Some(0.0));
    }
    let frac = (done.min(tot) as f64 / tot as f64).clamp(0.0, 1.0);
    if done == 0 || !elapsed_secs.is_finite() || elapsed_secs <= 0.0 || frac <= 0.0 {
        return (Some(frac), None);
    }
    if done >= tot {
        return (Some(1.0), Some(0.0));
    }
    let eta = (elapsed_secs * (1.0 - frac) / frac).max(0.0);
    let eta_opt = if eta.is_finite() { Some(eta) } else { None };
    (Some(frac), eta_opt)
}

/// Thread-safe throttled progress tracker for a single stage (usable from `rayon` parallel loops).
pub struct StageHeartbeat {
    stage: String,
    total: Option<u64>,
    start: Instant,
    done: AtomicU64,
    last_emit_ms: AtomicU64,
    last_bucket: AtomicU64,
    min_interval_ms: u64,
    min_step_pct: u64,
    finished: AtomicUsize,
}

impl StageHeartbeat {
    /// Start a stage heartbeat and immediately emit its `start` event.
    #[must_use]
    pub fn start(stage: impl Into<String>, total: Option<u64>, detail: &str) -> Self {
        let stage = stage.into();
        let msg = format_stage_start(&stage, detail);
        emit_heartbeat(&HeartbeatEvent {
            stage: stage.clone(),
            phase: "start",
            done: 0,
            total,
            fraction: total.map(|_| 0.0),
            elapsed_secs: 0.0,
            eta_secs: None,
            message: msg,
        });
        Self {
            stage,
            total,
            start: Instant::now(),
            done: AtomicU64::new(0),
            last_emit_ms: AtomicU64::new(0),
            last_bucket: AtomicU64::new(0),
            min_interval_ms: (DEFAULT_MIN_INTERVAL_SECS * 1000.0) as u64,
            min_step_pct: DEFAULT_MIN_STEP_PCT,
            finished: AtomicUsize::new(0),
        }
    }

    /// Override throttling thresholds (useful in unit tests).
    #[must_use]
    pub fn with_throttle(mut self, min_interval_secs: f64, min_step_pct: u64) -> Self {
        self.min_interval_ms = (min_interval_secs.max(0.0) * 1000.0) as u64;
        self.min_step_pct = min_step_pct.max(1);
        self
    }

    /// Check whether a progress line should be emitted for `(done, elapsed_secs)` and,
    /// if so, atomically advance the throttle state and return the event.
    pub fn try_build_progress_at(&self, done: u64, elapsed_secs: f64) -> Option<HeartbeatEvent> {
        let elapsed_ms = if elapsed_secs.is_finite() && elapsed_secs > 0.0 {
            (elapsed_secs * 1000.0) as u64
        } else {
            0
        };
        let last_ms = self.last_emit_ms.load(Ordering::Relaxed);
        if elapsed_ms.saturating_sub(last_ms) < self.min_interval_ms {
            return None;
        }
        let last_b = self.last_bucket.load(Ordering::Relaxed);
        let bucket = match self.total {
            Some(tot) if tot > 0 => {
                let pct = ((done.min(tot) as f64 / tot as f64) * 100.0).floor() as u64;
                pct / self.min_step_pct
            }
            _ => last_b + 1,
        };
        let at_end = self.total.is_some_and(|t| t > 0 && done >= t);
        if bucket <= last_b && !at_end {
            return None;
        }
        // Claim this emission slot atomically so concurrent rayon threads emit at most one line.
        if self
            .last_emit_ms
            .compare_exchange(last_ms, elapsed_ms, Ordering::Relaxed, Ordering::Relaxed)
            .is_err()
        {
            return None;
        }
        self.last_bucket.store(bucket, Ordering::Relaxed);
        let (fraction, eta_secs) = estimate_eta(done, self.total, elapsed_secs);
        let message = format_stage_progress(&self.stage, done, self.total, elapsed_secs, eta_secs);
        Some(HeartbeatEvent {
            stage: self.stage.clone(),
            phase: "progress",
            done,
            total: self.total,
            fraction,
            elapsed_secs,
            eta_secs,
            message,
        })
    }

    /// Increment completed work by `delta` and emit a throttled progress heartbeat if due.
    pub fn inc(&self, delta: u64) {
        let done = self.done.fetch_add(delta, Ordering::Relaxed) + delta;
        let elapsed = self.start.elapsed().as_secs_f64();
        if let Some(ev) = self.try_build_progress_at(done, elapsed) {
            emit_heartbeat(&ev);
        }
    }

    /// Set absolute completed work and emit a throttled progress heartbeat if due.
    pub fn set(&self, done: u64) {
        self.done.store(done, Ordering::Relaxed);
        let elapsed = self.start.elapsed().as_secs_f64();
        if let Some(ev) = self.try_build_progress_at(done, elapsed) {
            emit_heartbeat(&ev);
        }
    }

    /// Emit the stage completion heartbeat with elapsed time.
    pub fn finish(&self, detail: &str) {
        if self.finished.swap(1, Ordering::Relaxed) != 0 {
            return;
        }
        let elapsed = self.start.elapsed().as_secs_f64();
        let done = self
            .total
            .unwrap_or_else(|| self.done.load(Ordering::Relaxed));
        let msg = format_stage_end(&self.stage, elapsed, detail);
        emit_heartbeat(&HeartbeatEvent {
            stage: self.stage.clone(),
            phase: "end",
            done,
            total: self.total,
            fraction: Some(1.0),
            elapsed_secs: elapsed,
            eta_secs: Some(0.0),
            message: msg,
        });
    }

    /// Elapsed wall time since `start()` was called.
    #[must_use]
    pub fn elapsed_secs(&self) -> f64 {
        self.start.elapsed().as_secs_f64()
    }
}

impl Drop for StageHeartbeat {
    fn drop(&mut self) {
        self.finish("");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    #[test]
    fn heartbeat_throttling_enforces_10s_and_10pct_steps() {
        let hb = StageHeartbeat::start("Direct J/K", Some(100), "100 batches");
        // At 5 s and 50%: blocked by 10 s interval
        assert!(hb.try_build_progress_at(50, 5.0).is_none());
        // At 10 s and 5%: blocked by 10% step
        assert!(hb.try_build_progress_at(5, 10.0).is_none());
        // At 10 s and 15%: emits (bucket 1, >= 10 s)
        let ev1 = hb
            .try_build_progress_at(15, 10.0)
            .expect("should emit at 10s/15%");
        assert_eq!(ev1.phase, "progress");
        assert!((ev1.fraction.unwrap() - 0.15).abs() < 1e-12);
        assert!(ev1.eta_secs.unwrap() > 0.0);
        assert!(ev1.message.contains("15% (15/100)"));
        assert!(ev1.message.contains("ETA ~"));
        // At 15 s and 40%: blocked by 10 s interval since last emit (10 s)
        assert!(hb.try_build_progress_at(40, 15.0).is_none());
        // At 20 s and 19%: blocked by same 10% bucket (bucket 1)
        assert!(hb.try_build_progress_at(19, 20.0).is_none());
        // At 22 s and 25%: emits (bucket 2, >= 10 s since 10 s)
        let ev2 = hb
            .try_build_progress_at(25, 22.0)
            .expect("should emit at 22s/25%");
        assert!(ev2.message.contains("25% (25/100)"));
    }

    #[test]
    fn heartbeat_sink_and_cycle_1_prefix_format() {
        let events: Arc<Mutex<Vec<HeartbeatEvent>>> = Arc::new(Mutex::new(Vec::new()));
        let cap = Arc::clone(&events);
        let _guard = install_heartbeat_sink(Some(Arc::new(move |ev| {
            if ev.stage == "XC pass" {
                cap.lock().unwrap().push(ev.clone());
            }
        })));
        set_active_scf_cycle(1);
        let hb = StageHeartbeat::start("XC pass", Some(40), "40 batches");
        hb.finish("40 batches");
        clear_active_scf_cycle();

        let got = events.lock().unwrap();
        assert_eq!(got.len(), 2);
        assert_eq!(got[0].phase, "start");
        assert!(got[0].message.contains("Cycle 1 in progress"));
        assert!(got[0].message.contains("XC pass started (40 batches)"));
        assert_eq!(got[1].phase, "end");
        assert!(got[1].message.contains("XC pass finished in "));
        assert_eq!(got[1].fraction, Some(1.0));
        assert_eq!(got[1].eta_secs, Some(0.0));
    }

    #[test]
    fn eta_handles_edge_cases_safely() {
        assert_eq!(estimate_eta(0, Some(100), 10.0), (Some(0.0), None));
        assert_eq!(estimate_eta(50, Some(100), 0.0), (Some(0.5), None));
        assert_eq!(estimate_eta(100, Some(100), 10.0), (Some(1.0), Some(0.0)));
        assert_eq!(estimate_eta(50, Some(100), f64::NAN), (Some(0.5), None));
        assert_eq!(estimate_eta(50, None, 10.0), (None, None));
        assert_eq!(format_hms(f64::NAN), "00:00:00");
        assert_eq!(format_hms(3725.0), "01:02:05");
    }
}
