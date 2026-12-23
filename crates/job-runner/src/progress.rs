//! Structured progress tracking, log formatting, and ETA estimation for OpenQC jobs.

use serde::{Deserialize, Serialize};

/// Owned structured progress event emitted by `job-runner` and forwarded over JSON-RPC as `event.progress`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProgressPayload {
    pub stage: String,
    pub stage_index: usize,
    pub stage_count: usize,
    pub index: usize,
    pub total: Option<usize>,
    pub fraction: Option<f64>,
    pub eta_secs: Option<f64>,
    pub message: String,
}

/// Format seconds as `HH:MM:SS`.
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

/// Tracks SCF convergence error history and computes log-scale progress % and linear-fit ETA.
#[derive(Debug, Clone, Default)]
pub struct ScfProgressTracker {
    initial_err: Option<f64>,
    recent: Vec<(f64, f64)>, // (cycle, log10(err))
}

impl ScfProgressTracker {
    /// Record one SCF cycle's slowest active error ratio (`err` and `target`) and return
    /// `(conv_pct, est_cycles_left, est_secs_left)`.
    ///
    /// Never panics for flat, oscillating, diverging, zero, NaN, or single-cycle histories.
    pub fn record(
        &mut self,
        cycle: usize,
        max_cycles: usize,
        err: f64,
        target: f64,
        s_per_cyc: f64,
    ) -> (u8, Option<usize>, Option<f64>) {
        if !err.is_finite() || !target.is_finite() || target <= 0.0 {
            return (0, None, None);
        }
        let clamped_err = err.max(target * 1.0e-3);
        let init = *self.initial_err.get_or_insert(clamped_err.max(target));
        let log_init = init.log10();
        let log_target = target.log10();
        let log_cur = clamped_err.log10();

        let denom = log_init - log_target;
        let pct = if err <= target {
            100.0
        } else if denom > 1.0e-12 {
            ((log_init - log_cur) / denom * 100.0).clamp(0.0, 99.0)
        } else {
            0.0
        };
        let conv_pct = pct.round() as u8;

        self.recent.push((cycle as f64, log_cur));
        if self.recent.len() > 3 {
            self.recent.remove(0);
        }

        // Only estimate from cycle 4 onward with 3 recent samples
        if cycle < 4 || self.recent.len() < 3 || err <= target {
            return (conv_pct, None, None);
        }

        // Simple least-squares slope of log10(err) vs cycle index
        let n = self.recent.len() as f64;
        let sum_x: f64 = self.recent.iter().map(|p| p.0).sum();
        let sum_y: f64 = self.recent.iter().map(|p| p.1).sum();
        let sum_xx: f64 = self.recent.iter().map(|p| p.0 * p.0).sum();
        let sum_xy: f64 = self.recent.iter().map(|p| p.0 * p.1).sum();
        let var_x = n * sum_xx - sum_x * sum_x;
        if var_x.abs() < 1.0e-12 {
            return (conv_pct, None, None);
        }
        let slope = (n * sum_xy - sum_x * sum_y) / var_x;
        // Negative slope means error is decreasing
        if !slope.is_finite() || slope >= -1.0e-4 {
            return (conv_pct, None, None);
        }
        let remaining_log = log_cur - log_target;
        if remaining_log <= 0.0 {
            return (conv_pct, Some(0), Some(0.0));
        }
        let raw_left = (remaining_log / (-slope)).ceil();
        if !raw_left.is_finite() || raw_left < 0.0 {
            return (conv_pct, None, None);
        }
        let cap = max_cycles.saturating_sub(cycle).max(1) as f64;
        let est_left = raw_left.min(cap).max(0.0) as usize;
        let est_secs = if s_per_cyc.is_finite() && s_per_cyc > 0.0 {
            Some((est_left as f64 * s_per_cyc).max(0.0))
        } else {
            None
        };
        (conv_pct, Some(est_left), est_secs)
    }
}

/// Format an SCF cycle log line (guaranteed `< 140` chars).
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn format_scf_line(
    cycle: usize,
    max_cycles: usize,
    energy_ha: f64,
    de_ha: f64,
    rms_dp: f64,
    comm_err: Option<f64>,
    conv_pct: u8,
    s_per_cyc: f64,
    est_left: Option<usize>,
    est_secs: Option<f64>,
) -> String {
    let comm_s = comm_err.map_or_else(|| "n/a".into(), |v| format!("{v:.1e}"));
    let de_s = if cycle <= 1 {
        "n/a".to_string()
    } else {
        format!("{de_ha:.1e}")
    };
    let mut line = format!(
        "SCF Cycle {cycle:>3}/{max_cycles} | E={energy_ha:.9} | dE={de_s} | RMS={rms_dp:.1e} | [F,D]={comm_s} | conv {conv_pct}% | {s_per_cyc:.2} s/cyc"
    );
    if let Some(left) = est_left {
        if let Some(secs) = est_secs {
            line.push_str(&format!(" | est.~{left} (~{secs:.1}s)"));
        } else {
            line.push_str(&format!(" | est.~{left}"));
        }
    }
    if line.len() > 139 {
        line.truncate(139);
    }
    line
}

/// Format an optimization step log line.
#[must_use]
pub fn format_opt_line(
    step: usize,
    max_steps: usize,
    energy_ha: f64,
    max_force: f64,
    rms_force: f64,
    step_norm: f64,
    converged_criteria: usize,
) -> String {
    format!(
        "Opt step {step}/{max_steps} | E={energy_ha:.8} | maxF={max_force:.2e} | rmsF={rms_force:.2e} | step={step_norm:.2e} | conv {converged_criteria}/4"
    )
}

/// Format a Hessian displacement line (`6N+1` gradient evaluations).
#[must_use]
pub fn format_hessian_line(disp: usize, total: usize) -> String {
    format!("Hessian displacement {disp}/{total} (gradient evaluations)")
}

/// Format an IRC point line.
#[must_use]
pub fn format_irc_line(point: usize, direction: &str, max_points: usize, s: f64) -> String {
    format!("IRC point {point} ({direction}) of max {max_points} | s = {s:.4}")
}

/// Format a Scan point line.
#[must_use]
pub fn format_scan_line(point: usize, total: usize) -> String {
    format!("Scan point {point}/{total}")
}

/// Format a stage boundary progress banner.
#[must_use]
pub fn format_stage_banner(
    stage_index: usize,
    stage_count: usize,
    stage_name: &str,
    pct: Option<u8>,
    elapsed_secs: f64,
    eta_secs: Option<f64>,
) -> String {
    let pct_s = pct.map_or_else(|| "n/a".into(), |p| format!("{p}%"));
    let eta_s = eta_secs.map_or_else(|| "n/a".into(), |e| format!("~{}", format_hms(e)));
    format!(
        "[Job progress] stage {stage_index}/{stage_count} {stage_name} | {pct_s} | elapsed {} | ETA {eta_s}",
        format_hms(elapsed_secs)
    )
}

/// Pure GUI progress reducer (tested headlessly without opening a window).
#[derive(Debug, Clone, PartialEq)]
pub struct GuiProgressState {
    pub active: bool,
    pub stage: String,
    pub stage_index: usize,
    pub stage_count: usize,
    pub fraction: Option<f32>,
    pub eta_secs: Option<f64>,
    pub status_text: String,
}

impl Default for GuiProgressState {
    fn default() -> Self {
        Self {
            active: false,
            stage: "Idle".into(),
            stage_index: 0,
            stage_count: 0,
            fraction: None,
            eta_secs: None,
            status_text: "Idle".into(),
        }
    }
}

impl GuiProgressState {
    pub fn apply(&mut self, ev: &ProgressPayload) {
        self.active = true;
        self.stage = ev.stage.clone();
        self.stage_index = ev.stage_index;
        self.stage_count = ev.stage_count;
        self.fraction = ev
            .fraction
            .filter(|f| f.is_finite())
            .map(|f| f.clamp(0.0, 1.0) as f32);
        self.eta_secs = ev.eta_secs.filter(|e| e.is_finite() && *e >= 0.0);
        self.status_text = ev.message.clone();
    }

    pub fn finish(&mut self, summary: impl Into<String>) {
        self.active = false;
        self.fraction = Some(1.0);
        self.eta_secs = Some(0.0);
        self.status_text = summary.into();
    }

    pub fn reset_idle(&mut self) {
        *self = Self::default();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_formatters_and_length_bound() {
        let scf = format_scf_line(
            3,
            128,
            -76.010505986,
            -1.2e-4,
            3.4e-4,
            Some(2.1e-3),
            62,
            0.31,
            Some(4),
            Some(1.2),
        );
        assert!(scf.starts_with("SCF Cycle   3/128"));
        assert!(scf.contains("conv 62%"));
        assert!(scf.contains("0.31 s/cyc"));
        assert!(scf.contains("est.~4 (~1.2s)"));
        assert!(scf.len() < 140, "len={}", scf.len());

        let scf1 = format_scf_line(
            1,
            128,
            -76.01,
            -85.0,
            7.4e-2,
            Some(1.1),
            0,
            0.12,
            None,
            None,
        );
        assert!(
            scf1.contains("dE=n/a"),
            "cycle 1 should print dE=n/a: {scf1}"
        );

        assert!(format_opt_line(4, 50, -76.0, 1e-3, 5e-4, 2e-2, 2).starts_with("Opt step 4/50"));
        assert_eq!(
            format_hessian_line(7, 19),
            "Hessian displacement 7/19 (gradient evaluations)"
        );
        assert_eq!(
            format_irc_line(12, "forward", 50, 0.1234),
            "IRC point 12 (forward) of max 50 | s = 0.1234"
        );
        assert_eq!(format_scan_line(3, 11), "Scan point 3/11");
        assert_eq!(
            format_stage_banner(2, 3, "Freq", Some(41), 12.0, Some(18.0)),
            "[Job progress] stage 2/3 Freq | 41% | elapsed 00:00:12 | ETA ~00:00:18"
        );
    }

    #[test]
    fn scf_tracker_handles_flat_oscillating_and_single_cycle() {
        // Single cycle: no ETA yet
        let mut t = ScfProgressTracker::default();
        let (p, left, eta) = t.record(1, 128, 1.0, 1e-5, 0.2);
        assert_eq!(p, 0);
        assert_eq!(left, None);
        assert_eq!(eta, None);

        // Flat history: never panics, no ETA
        let mut flat = ScfProgressTracker::default();
        for c in 1..=6 {
            let (_, l, e) = flat.record(c, 128, 1e-2, 1e-5, 0.2);
            assert_eq!(l, None);
            assert_eq!(e, None);
        }

        // Oscillating history: never panics, never negative
        let mut osc = ScfProgressTracker::default();
        for (c, err) in [1e-1, 1e-2, 5e-2, 1e-2, 6e-2].into_iter().enumerate() {
            let (_, l, e) = osc.record(c + 1, 128, err, 1e-5, 0.3);
            if let Some(secs) = e {
                assert!(secs >= 0.0);
            }
            let _ = l;
        }

        // Monotonic decreasing history: produces ETA from cycle 4
        let mut mono = ScfProgressTracker::default();
        assert_eq!(mono.record(1, 128, 1e-1, 1e-5, 0.5).1, None);
        assert_eq!(mono.record(2, 128, 1e-2, 1e-5, 0.5).1, None);
        assert_eq!(mono.record(3, 128, 1e-3, 1e-5, 0.5).1, None);
        let (pct, left, secs) = mono.record(4, 128, 1e-4, 1e-5, 0.5);
        assert!(pct >= 70);
        assert_eq!(left, Some(1));
        assert!(secs.unwrap() >= 0.0);
    }

    #[test]
    fn rpc_payload_serialization_and_gui_reducer() {
        let ev = ProgressPayload {
            stage: "SCF".into(),
            stage_index: 1,
            stage_count: 2,
            index: 4,
            total: Some(128),
            fraction: Some(0.62),
            eta_secs: Some(1.2),
            message: "SCF Cycle 4/128".into(),
        };
        let json = serde_json::to_value(&ev).expect("serialize");
        assert_eq!(json["stage"], "SCF");
        assert_eq!(json["stage_index"], 1);
        assert_eq!(json["stage_count"], 2);
        assert_eq!(json["index"], 4);
        assert_eq!(json["total"], 128);
        assert_eq!(json["fraction"], 0.62);

        let mut gui = GuiProgressState::default();
        assert!(!gui.active);
        gui.apply(&ev);
        assert!(gui.active);
        assert_eq!(gui.fraction, Some(0.62));
        assert_eq!(gui.status_text, "SCF Cycle 4/128");
        gui.finish("Done");
        assert!(!gui.active);
        assert_eq!(gui.fraction, Some(1.0));
    }
}
