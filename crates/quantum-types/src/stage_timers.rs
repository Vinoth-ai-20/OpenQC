//! Thread-safe, low-overhead stage timers and execution counters.
//!
//! Honors `OPENQC_TIMERS=0` to disable timing/counter instrumentation at zero timer cost.

use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum Stage {
    SetupAndBasis = 0,
    OneElectronIntegrals = 1,
    SchwarzAndScreening = 2,
    EriJkBuild = 3,
    EriCacheBuild = 4,
    EriCachedContraction = 5,
    DftGridBuild = 6,
    AoValuesOnGrid = 7,
    XcEvaluation = 8,
    Diagonalization = 9,
    DiisAndLinearAlgebra = 10,
    DensityBuild = 11,
    Gradient1e = 12,
    Gradient2e = 13,
    GradientXc = 14,
    HessianDisplacements = 15,
    PostScf = 16,
    IoAndLogging = 17,
}

impl Stage {
    pub const COUNT: usize = 18;

    pub const ALL: [Stage; Self::COUNT] = [
        Stage::SetupAndBasis,
        Stage::OneElectronIntegrals,
        Stage::SchwarzAndScreening,
        Stage::EriJkBuild,
        Stage::EriCacheBuild,
        Stage::EriCachedContraction,
        Stage::DftGridBuild,
        Stage::AoValuesOnGrid,
        Stage::XcEvaluation,
        Stage::Diagonalization,
        Stage::DiisAndLinearAlgebra,
        Stage::DensityBuild,
        Stage::Gradient1e,
        Stage::Gradient2e,
        Stage::GradientXc,
        Stage::HessianDisplacements,
        Stage::PostScf,
        Stage::IoAndLogging,
    ];

    pub const fn key(self) -> &'static str {
        match self {
            Stage::SetupAndBasis => "setup_and_basis",
            Stage::OneElectronIntegrals => "one_electron_integrals",
            Stage::SchwarzAndScreening => "schwarz_and_screening",
            Stage::EriJkBuild => "eri_jk_build",
            Stage::EriCacheBuild => "eri_cache_build",
            Stage::EriCachedContraction => "eri_cached_contraction",
            Stage::DftGridBuild => "dft_grid_build",
            Stage::AoValuesOnGrid => "ao_values_on_grid",
            Stage::XcEvaluation => "xc_evaluation",
            Stage::Diagonalization => "diagonalization",
            Stage::DiisAndLinearAlgebra => "diis_and_linear_algebra",
            Stage::DensityBuild => "density_build",
            Stage::Gradient1e => "gradient_1e",
            Stage::Gradient2e => "gradient_2e",
            Stage::GradientXc => "gradient_xc",
            Stage::HessianDisplacements => "hessian_displacements",
            Stage::PostScf => "post_scf",
            Stage::IoAndLogging => "io_and_logging",
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Stage::SetupAndBasis => "Setup & basis",
            Stage::OneElectronIntegrals => "One-electron integrals",
            Stage::SchwarzAndScreening => "Schwarz & screening",
            Stage::EriJkBuild => "ERI / J-K build (direct)",
            Stage::EriCacheBuild => "ERI cache build",
            Stage::EriCachedContraction => "ERI cached contraction",
            Stage::DftGridBuild => "DFT grid build",
            Stage::AoValuesOnGrid => "AO values on grid",
            Stage::XcEvaluation => "XC evaluation (rho, Vxc)",
            Stage::Diagonalization => "Diagonalization",
            Stage::DiisAndLinearAlgebra => "DIIS & linear algebra",
            Stage::DensityBuild => "Density build",
            Stage::Gradient1e => "Gradient 1e",
            Stage::Gradient2e => "Gradient 2e",
            Stage::GradientXc => "Gradient XC",
            Stage::HessianDisplacements => "Hessian displacements",
            Stage::PostScf => "Post-SCF",
            Stage::IoAndLogging => "I/O & logging",
        }
    }
}

struct StageSlot {
    wall_ns: AtomicU64,
    busy_ns: AtomicU64,
    calls: AtomicU64,
}

impl StageSlot {
    const fn new() -> Self {
        Self {
            wall_ns: AtomicU64::new(0),
            busy_ns: AtomicU64::new(0),
            calls: AtomicU64::new(0),
        }
    }

    fn reset(&self) {
        self.wall_ns.store(0, Ordering::Relaxed);
        self.busy_ns.store(0, Ordering::Relaxed);
        self.calls.store(0, Ordering::Relaxed);
    }
}

pub struct StageTimers {
    stages: [StageSlot; Stage::COUNT],
    scf_cycles: AtomicU64,
    eri_quartets_total: AtomicU64,
    eri_quartets_screened: AtomicU64,
    eri_quartets_computed: AtomicU64,
    grid_points: AtomicU64,
    grid_batches: AtomicU64,
    gradient_evaluations: AtomicU64,
    matmul_count: AtomicU64,
    matmul_flops: AtomicU64,
    matmul_max_dim: AtomicU64,
    cuda_h2d_bytes: AtomicU64,
    cuda_h2d_ns: AtomicU64,
    cuda_d2h_bytes: AtomicU64,
    cuda_d2h_ns: AtomicU64,
    peak_memory_bytes: AtomicU64,
    eri_cache_bytes: AtomicU64,
    eri_cache_build_ns: AtomicU64,
    eri_cache_integrals: AtomicU64,
    eri_cache_needed_bytes: AtomicU64,
    eri_cache_budget_bytes: AtomicU64,
    eri_cache_disabled_needed_bytes: AtomicU64,
    eri_cache_disabled_budget_bytes: AtomicU64,
    ao_cache_used: AtomicU64,
    ao_cache_cached_batches: AtomicU64,
    ao_cache_total_batches: AtomicU64,
    ao_cache_needed_bytes: AtomicU64,
    ao_cache_budget_bytes: AtomicU64,
    xc_points_evaluated: AtomicU64,
    xc_points_skipped_cutoff: AtomicU64,
    xc_rho_lt_1e10: AtomicU64,
    xc_rho_lt_1e12: AtomicU64,
    xc_rho_lt_1e14: AtomicU64,
    xc_rho_lt_1e16: AtomicU64,
    xc_ao_subnormals: AtomicU64,
    xc_input_subnormals: AtomicU64,
    xc_output_subnormals: AtomicU64,
}

impl StageTimers {
    const fn new() -> Self {
        Self {
            stages: [
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
                StageSlot::new(),
            ],
            scf_cycles: AtomicU64::new(0),
            eri_quartets_total: AtomicU64::new(0),
            eri_quartets_screened: AtomicU64::new(0),
            eri_quartets_computed: AtomicU64::new(0),
            grid_points: AtomicU64::new(0),
            grid_batches: AtomicU64::new(0),
            gradient_evaluations: AtomicU64::new(0),
            matmul_count: AtomicU64::new(0),
            matmul_flops: AtomicU64::new(0),
            matmul_max_dim: AtomicU64::new(0),
            cuda_h2d_bytes: AtomicU64::new(0),
            cuda_h2d_ns: AtomicU64::new(0),
            cuda_d2h_bytes: AtomicU64::new(0),
            cuda_d2h_ns: AtomicU64::new(0),
            peak_memory_bytes: AtomicU64::new(0),
            eri_cache_bytes: AtomicU64::new(0),
            eri_cache_build_ns: AtomicU64::new(0),
            eri_cache_integrals: AtomicU64::new(0),
            eri_cache_needed_bytes: AtomicU64::new(0),
            eri_cache_budget_bytes: AtomicU64::new(0),
            eri_cache_disabled_needed_bytes: AtomicU64::new(0),
            eri_cache_disabled_budget_bytes: AtomicU64::new(0),
            ao_cache_used: AtomicU64::new(0),
            ao_cache_cached_batches: AtomicU64::new(0),
            ao_cache_total_batches: AtomicU64::new(0),
            ao_cache_needed_bytes: AtomicU64::new(0),
            ao_cache_budget_bytes: AtomicU64::new(0),
            xc_points_evaluated: AtomicU64::new(0),
            xc_points_skipped_cutoff: AtomicU64::new(0),
            xc_rho_lt_1e10: AtomicU64::new(0),
            xc_rho_lt_1e12: AtomicU64::new(0),
            xc_rho_lt_1e14: AtomicU64::new(0),
            xc_rho_lt_1e16: AtomicU64::new(0),
            xc_ao_subnormals: AtomicU64::new(0),
            xc_input_subnormals: AtomicU64::new(0),
            xc_output_subnormals: AtomicU64::new(0),
        }
    }

    fn reset(&self) {
        for slot in &self.stages {
            slot.reset();
        }
        self.scf_cycles.store(0, Ordering::Relaxed);
        self.eri_quartets_total.store(0, Ordering::Relaxed);
        self.eri_quartets_screened.store(0, Ordering::Relaxed);
        self.eri_quartets_computed.store(0, Ordering::Relaxed);
        self.grid_points.store(0, Ordering::Relaxed);
        self.grid_batches.store(0, Ordering::Relaxed);
        self.gradient_evaluations.store(0, Ordering::Relaxed);
        self.matmul_count.store(0, Ordering::Relaxed);
        self.matmul_flops.store(0, Ordering::Relaxed);
        self.matmul_max_dim.store(0, Ordering::Relaxed);
        self.cuda_h2d_bytes.store(0, Ordering::Relaxed);
        self.cuda_h2d_ns.store(0, Ordering::Relaxed);
        self.cuda_d2h_bytes.store(0, Ordering::Relaxed);
        self.cuda_d2h_ns.store(0, Ordering::Relaxed);
        self.peak_memory_bytes.store(0, Ordering::Relaxed);
        self.eri_cache_bytes.store(0, Ordering::Relaxed);
        self.eri_cache_build_ns.store(0, Ordering::Relaxed);
        self.eri_cache_integrals.store(0, Ordering::Relaxed);
        self.eri_cache_needed_bytes.store(0, Ordering::Relaxed);
        self.eri_cache_budget_bytes.store(0, Ordering::Relaxed);
        self.eri_cache_disabled_needed_bytes
            .store(0, Ordering::Relaxed);
        self.eri_cache_disabled_budget_bytes
            .store(0, Ordering::Relaxed);
        self.ao_cache_used.store(0, Ordering::Relaxed);
        self.ao_cache_cached_batches.store(0, Ordering::Relaxed);
        self.ao_cache_total_batches.store(0, Ordering::Relaxed);
        self.ao_cache_needed_bytes.store(0, Ordering::Relaxed);
        self.ao_cache_budget_bytes.store(0, Ordering::Relaxed);
        self.xc_points_evaluated.store(0, Ordering::Relaxed);
        self.xc_points_skipped_cutoff.store(0, Ordering::Relaxed);
        self.xc_rho_lt_1e10.store(0, Ordering::Relaxed);
        self.xc_rho_lt_1e12.store(0, Ordering::Relaxed);
        self.xc_rho_lt_1e14.store(0, Ordering::Relaxed);
        self.xc_rho_lt_1e16.store(0, Ordering::Relaxed);
        self.xc_ao_subnormals.store(0, Ordering::Relaxed);
        self.xc_input_subnormals.store(0, Ordering::Relaxed);
        self.xc_output_subnormals.store(0, Ordering::Relaxed);
    }
}

static GLOBAL_TIMERS: StageTimers = StageTimers::new();

/// Returns `true` unless `OPENQC_TIMERS=0` is set in the process environment.
#[inline]
pub fn timers_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| std::env::var("OPENQC_TIMERS").ok().as_deref() != Some("0"))
}

/// Reset all stage timers and counters (called at the start of a job).
pub fn reset() {
    if timers_enabled() {
        GLOBAL_TIMERS.reset();
    }
}

/// RAII guard timing a stage on the calling thread.
///
/// When `record_caller_busy` is `true`, elapsed nanoseconds are also added to `busy_ns`.
/// For `rayon` parallel regions, use [`parallel_scope`] + [`thread_busy_scope`] so `wall_ns`
/// reflects caller wall time and `busy_ns` reflects summed thread busy time.
pub struct StageGuard {
    stage: Stage,
    start: Option<Instant>,
    record_caller_busy: bool,
}

impl Drop for StageGuard {
    fn drop(&mut self) {
        if let Some(t0) = self.start {
            let ns = t0.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64;
            let slot = &GLOBAL_TIMERS.stages[self.stage as usize];
            slot.wall_ns.fetch_add(ns, Ordering::Relaxed);
            slot.calls.fetch_add(1, Ordering::Relaxed);
            if self.record_caller_busy {
                slot.busy_ns.fetch_add(ns, Ordering::Relaxed);
            }
        }
    }
}

/// Time a sequential stage (`wall_ns`, `busy_ns`, and `calls`).
#[inline]
pub fn scope(stage: Stage) -> StageGuard {
    StageGuard {
        stage,
        start: if timers_enabled() {
            Some(Instant::now())
        } else {
            None
        },
        record_caller_busy: true,
    }
}

/// Time the caller wall time of a parallel stage (`wall_ns` and `calls` only; worker busy time
/// is accumulated separately via [`thread_busy_scope`] or [`add_busy_ns`]).
#[inline]
pub fn parallel_scope(stage: Stage) -> StageGuard {
    StageGuard {
        stage,
        start: if timers_enabled() {
            Some(Instant::now())
        } else {
            None
        },
        record_caller_busy: false,
    }
}

/// RAII guard summing per-thread busy time in a parallel region into `busy_ns`.
pub struct ThreadBusyGuard {
    stage: Stage,
    start: Option<Instant>,
}

impl Drop for ThreadBusyGuard {
    fn drop(&mut self) {
        if let Some(t0) = self.start {
            let ns = t0.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64;
            GLOBAL_TIMERS.stages[self.stage as usize]
                .busy_ns
                .fetch_add(ns, Ordering::Relaxed);
        }
    }
}

#[inline]
pub fn thread_busy_scope(stage: Stage) -> ThreadBusyGuard {
    ThreadBusyGuard {
        stage,
        start: if timers_enabled() {
            Some(Instant::now())
        } else {
            None
        },
    }
}

#[inline]
pub fn add_busy_ns(stage: Stage, ns: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS.stages[stage as usize]
            .busy_ns
            .fetch_add(ns, Ordering::Relaxed);
    }
}

#[inline]
pub fn inc_scf_cycles(n: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS.scf_cycles.fetch_add(n, Ordering::Relaxed);
    }
}

#[inline]
pub fn inc_eri_quartets(total: u64, screened: u64, computed: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .eri_quartets_total
            .fetch_add(total, Ordering::Relaxed);
        GLOBAL_TIMERS
            .eri_quartets_screened
            .fetch_add(screened, Ordering::Relaxed);
        GLOBAL_TIMERS
            .eri_quartets_computed
            .fetch_add(computed, Ordering::Relaxed);
    }
}

#[inline]
pub fn inc_grid(points: u64, batches: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .grid_points
            .fetch_add(points, Ordering::Relaxed);
        GLOBAL_TIMERS
            .grid_batches
            .fetch_add(batches, Ordering::Relaxed);
    }
}

#[inline]
pub fn inc_gradient_evaluations(n: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .gradient_evaluations
            .fetch_add(n, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_matmul(m: usize, k: usize, n: usize) {
    if timers_enabled() {
        GLOBAL_TIMERS.matmul_count.fetch_add(1, Ordering::Relaxed);
        let flops = 2u64
            .saturating_mul(m as u64)
            .saturating_mul(k as u64)
            .saturating_mul(n as u64);
        GLOBAL_TIMERS
            .matmul_flops
            .fetch_add(flops, Ordering::Relaxed);
        let max_d = m.max(k).max(n) as u64;
        GLOBAL_TIMERS
            .matmul_max_dim
            .fetch_max(max_d, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_cuda_h2d(bytes: u64, ns: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .cuda_h2d_bytes
            .fetch_add(bytes, Ordering::Relaxed);
        GLOBAL_TIMERS.cuda_h2d_ns.fetch_add(ns, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_cuda_d2h(bytes: u64, ns: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .cuda_d2h_bytes
            .fetch_add(bytes, Ordering::Relaxed);
        GLOBAL_TIMERS.cuda_d2h_ns.fetch_add(ns, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_peak_memory_bytes(bytes: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .peak_memory_bytes
            .fetch_max(bytes, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_eri_cache(bytes: u64, build_ns: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .eri_cache_bytes
            .fetch_add(bytes, Ordering::Relaxed);
        GLOBAL_TIMERS
            .eri_cache_build_ns
            .fetch_add(build_ns, Ordering::Relaxed);
    }
}

/// Returns `true` when `OPENQC_XC_STATS=1` is set in the process environment.
#[inline]
pub fn xc_stats_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| std::env::var("OPENQC_XC_STATS").ok().as_deref() == Some("1"))
}

#[inline]
pub fn record_eri_cache_integrals(count: u64) {
    if timers_enabled() {
        GLOBAL_TIMERS
            .eri_cache_integrals
            .fetch_add(count, Ordering::Relaxed);
    }
}

#[inline]
pub fn record_ao_subnormals(count: u64) {
    if count > 0 && xc_stats_enabled() {
        GLOBAL_TIMERS
            .xc_ao_subnormals
            .fetch_add(count, Ordering::Relaxed);
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
pub fn record_xc_stats(
    points_evaluated: u64,
    points_skipped_cutoff: u64,
    rho_lt_1e10: u64,
    rho_lt_1e12: u64,
    rho_lt_1e14: u64,
    rho_lt_1e16: u64,
    input_subnormals: u64,
    output_subnormals: u64,
) {
    if !xc_stats_enabled() {
        return;
    }
    GLOBAL_TIMERS
        .xc_points_evaluated
        .fetch_add(points_evaluated, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_points_skipped_cutoff
        .fetch_add(points_skipped_cutoff, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_rho_lt_1e10
        .fetch_add(rho_lt_1e10, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_rho_lt_1e12
        .fetch_add(rho_lt_1e12, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_rho_lt_1e14
        .fetch_add(rho_lt_1e14, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_rho_lt_1e16
        .fetch_add(rho_lt_1e16, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_input_subnormals
        .fetch_add(input_subnormals, Ordering::Relaxed);
    GLOBAL_TIMERS
        .xc_output_subnormals
        .fetch_add(output_subnormals, Ordering::Relaxed);
}

#[derive(Debug, Clone, Serialize)]
pub struct XcStatsSnapshot {
    pub points_evaluated: u64,
    pub points_skipped_cutoff: u64,
    pub rho_lt_1e10: u64,
    pub rho_lt_1e12: u64,
    pub rho_lt_1e14: u64,
    pub rho_lt_1e16: u64,
    pub ao_subnormals: u64,
    pub input_subnormals: u64,
    pub output_subnormals: u64,
}

#[inline]
pub fn record_eri_cache_decision(needed_bytes: u64, budget_bytes: u64) {
    GLOBAL_TIMERS
        .eri_cache_needed_bytes
        .store(needed_bytes, Ordering::Relaxed);
    GLOBAL_TIMERS
        .eri_cache_budget_bytes
        .store(budget_bytes, Ordering::Relaxed);
}

#[inline]
pub fn record_ao_cache_decision(
    cached_batches: usize,
    total_batches: usize,
    needed_bytes: u64,
    budget_bytes: u64,
) {
    let all_cached = u64::from(total_batches > 0 && cached_batches == total_batches);
    GLOBAL_TIMERS
        .ao_cache_used
        .store(all_cached, Ordering::Relaxed);
    GLOBAL_TIMERS
        .ao_cache_cached_batches
        .store(cached_batches as u64, Ordering::Relaxed);
    GLOBAL_TIMERS
        .ao_cache_total_batches
        .store(total_batches as u64, Ordering::Relaxed);
    GLOBAL_TIMERS
        .ao_cache_needed_bytes
        .store(needed_bytes, Ordering::Relaxed);
    GLOBAL_TIMERS
        .ao_cache_budget_bytes
        .store(budget_bytes, Ordering::Relaxed);
}

#[inline]
pub fn record_eri_cache_disabled(needed_bytes: u64, budget_bytes: u64) {
    GLOBAL_TIMERS
        .eri_cache_disabled_needed_bytes
        .store(needed_bytes, Ordering::Relaxed);
    GLOBAL_TIMERS
        .eri_cache_disabled_budget_bytes
        .store(budget_bytes, Ordering::Relaxed);
}

#[derive(Debug, Clone, Serialize)]
pub struct StageTimingEntry {
    pub key: String,
    pub label: String,
    pub wall_secs: f64,
    pub busy_secs: f64,
    pub percent_of_total: f64,
    pub calls: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExecutionCounters {
    pub scf_cycles: u64,
    pub eri_quartets_total: u64,
    pub eri_quartets_screened: u64,
    pub eri_quartets_computed: u64,
    pub grid_points: u64,
    pub grid_batches: u64,
    pub gradient_evaluations: u64,
    pub matmul_count: u64,
    pub matmul_flops: u64,
    pub matmul_max_dim: u64,
    pub cuda_h2d_bytes: u64,
    pub cuda_h2d_secs: f64,
    pub cuda_d2h_bytes: u64,
    pub cuda_d2h_secs: f64,
    pub peak_memory_bytes: u64,
    pub eri_cache_used: bool,
    pub eri_cache_bytes: u64,
    pub eri_cache_build_secs: f64,
    pub eri_cache_integrals: u64,
    pub eri_cache_ns_per_integral_per_cycle: f64,
    pub eri_cache_needed_bytes: u64,
    pub eri_cache_budget_bytes: u64,
    pub eri_cache_disabled_needed_bytes: u64,
    pub eri_cache_disabled_budget_bytes: u64,
    pub ao_cache_used: bool,
    pub ao_cache_cached_batches: u64,
    pub ao_cache_total_batches: u64,
    pub ao_cache_needed_bytes: u64,
    pub ao_cache_budget_bytes: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct StageTimingsSnapshot {
    pub enabled: bool,
    pub total_wall_secs: f64,
    pub summed_stage_wall_secs: f64,
    pub stages: Vec<StageTimingEntry>,
    pub counters: ExecutionCounters,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub xc_stats: Option<XcStatsSnapshot>,
}

pub fn snapshot(total_wall_ns: u64) -> StageTimingsSnapshot {
    let enabled = timers_enabled();
    let total_wall_secs = total_wall_ns as f64 / 1.0e9;
    let mut summed_ns = 0_u64;
    let mut stages = Vec::with_capacity(Stage::COUNT);
    for stage in Stage::ALL {
        let slot = &GLOBAL_TIMERS.stages[stage as usize];
        let w_ns = slot.wall_ns.load(Ordering::Relaxed);
        let b_ns = slot.busy_ns.load(Ordering::Relaxed);
        let calls = slot.calls.load(Ordering::Relaxed);
        summed_ns = summed_ns.saturating_add(w_ns);
        let w_s = w_ns as f64 / 1.0e9;
        let b_s = b_ns as f64 / 1.0e9;
        let pct = if total_wall_ns > 0 {
            100.0 * (w_ns as f64) / (total_wall_ns as f64)
        } else {
            0.0
        };
        stages.push(StageTimingEntry {
            key: stage.key().to_string(),
            label: stage.label().to_string(),
            wall_secs: w_s,
            busy_secs: b_s,
            percent_of_total: pct,
            calls,
        });
    }
    let eri_cache_integrals = GLOBAL_TIMERS.eri_cache_integrals.load(Ordering::Relaxed);
    let contract_slot = &GLOBAL_TIMERS.stages[Stage::EriCachedContraction as usize];
    let contract_ns = contract_slot.wall_ns.load(Ordering::Relaxed);
    let contract_calls = contract_slot.calls.load(Ordering::Relaxed);
    let eri_cache_ns_per_integral_per_cycle = if eri_cache_integrals > 0 && contract_calls > 0 {
        (contract_ns as f64) / ((eri_cache_integrals as f64) * (contract_calls as f64))
    } else {
        0.0
    };
    let xc_stats = if xc_stats_enabled() {
        Some(XcStatsSnapshot {
            points_evaluated: GLOBAL_TIMERS.xc_points_evaluated.load(Ordering::Relaxed),
            points_skipped_cutoff: GLOBAL_TIMERS
                .xc_points_skipped_cutoff
                .load(Ordering::Relaxed),
            rho_lt_1e10: GLOBAL_TIMERS.xc_rho_lt_1e10.load(Ordering::Relaxed),
            rho_lt_1e12: GLOBAL_TIMERS.xc_rho_lt_1e12.load(Ordering::Relaxed),
            rho_lt_1e14: GLOBAL_TIMERS.xc_rho_lt_1e14.load(Ordering::Relaxed),
            rho_lt_1e16: GLOBAL_TIMERS.xc_rho_lt_1e16.load(Ordering::Relaxed),
            ao_subnormals: GLOBAL_TIMERS.xc_ao_subnormals.load(Ordering::Relaxed),
            input_subnormals: GLOBAL_TIMERS.xc_input_subnormals.load(Ordering::Relaxed),
            output_subnormals: GLOBAL_TIMERS.xc_output_subnormals.load(Ordering::Relaxed),
        })
    } else {
        None
    };
    StageTimingsSnapshot {
        enabled,
        total_wall_secs,
        summed_stage_wall_secs: summed_ns as f64 / 1.0e9,
        stages,
        counters: ExecutionCounters {
            scf_cycles: GLOBAL_TIMERS.scf_cycles.load(Ordering::Relaxed),
            eri_quartets_total: GLOBAL_TIMERS.eri_quartets_total.load(Ordering::Relaxed),
            eri_quartets_screened: GLOBAL_TIMERS.eri_quartets_screened.load(Ordering::Relaxed),
            eri_quartets_computed: GLOBAL_TIMERS.eri_quartets_computed.load(Ordering::Relaxed),
            grid_points: GLOBAL_TIMERS.grid_points.load(Ordering::Relaxed),
            grid_batches: GLOBAL_TIMERS.grid_batches.load(Ordering::Relaxed),
            gradient_evaluations: GLOBAL_TIMERS.gradient_evaluations.load(Ordering::Relaxed),
            matmul_count: GLOBAL_TIMERS.matmul_count.load(Ordering::Relaxed),
            matmul_flops: GLOBAL_TIMERS.matmul_flops.load(Ordering::Relaxed),
            matmul_max_dim: GLOBAL_TIMERS.matmul_max_dim.load(Ordering::Relaxed),
            cuda_h2d_bytes: GLOBAL_TIMERS.cuda_h2d_bytes.load(Ordering::Relaxed),
            cuda_h2d_secs: GLOBAL_TIMERS.cuda_h2d_ns.load(Ordering::Relaxed) as f64 / 1.0e9,
            cuda_d2h_bytes: GLOBAL_TIMERS.cuda_d2h_bytes.load(Ordering::Relaxed),
            cuda_d2h_secs: GLOBAL_TIMERS.cuda_d2h_ns.load(Ordering::Relaxed) as f64 / 1.0e9,
            peak_memory_bytes: GLOBAL_TIMERS.peak_memory_bytes.load(Ordering::Relaxed),
            eri_cache_used: GLOBAL_TIMERS.eri_cache_bytes.load(Ordering::Relaxed) > 0,
            eri_cache_bytes: GLOBAL_TIMERS.eri_cache_bytes.load(Ordering::Relaxed),
            eri_cache_build_secs: GLOBAL_TIMERS.eri_cache_build_ns.load(Ordering::Relaxed) as f64
                / 1.0e9,
            eri_cache_integrals,
            eri_cache_ns_per_integral_per_cycle,
            eri_cache_needed_bytes: GLOBAL_TIMERS.eri_cache_needed_bytes.load(Ordering::Relaxed),
            eri_cache_budget_bytes: GLOBAL_TIMERS.eri_cache_budget_bytes.load(Ordering::Relaxed),
            eri_cache_disabled_needed_bytes: GLOBAL_TIMERS
                .eri_cache_disabled_needed_bytes
                .load(Ordering::Relaxed),
            eri_cache_disabled_budget_bytes: GLOBAL_TIMERS
                .eri_cache_disabled_budget_bytes
                .load(Ordering::Relaxed),
            ao_cache_used: GLOBAL_TIMERS.ao_cache_used.load(Ordering::Relaxed) != 0,
            ao_cache_cached_batches: GLOBAL_TIMERS
                .ao_cache_cached_batches
                .load(Ordering::Relaxed),
            ao_cache_total_batches: GLOBAL_TIMERS.ao_cache_total_batches.load(Ordering::Relaxed),
            ao_cache_needed_bytes: GLOBAL_TIMERS.ao_cache_needed_bytes.load(Ordering::Relaxed),
            ao_cache_budget_bytes: GLOBAL_TIMERS.ao_cache_budget_bytes.load(Ordering::Relaxed),
        },
        xc_stats,
    }
}

pub fn format_stage_timings_lines(snap: &StageTimingsSnapshot) -> Vec<String> {
    let mut lines = Vec::new();
    lines.push(" STAGE TIMINGS".to_string());
    lines.push(
        "------------------------------------------------------------------------------"
            .to_string(),
    );
    if !snap.enabled {
        lines.push(" Stage timers disabled (OPENQC_TIMERS=0)".to_string());
        return lines;
    }
    lines.push(format!(
        " {:<26} | {:>9} | {:>9} | {:>7} | {:>8}",
        "Stage", "Wall (s)", "Busy (s)", "%Total", "Calls"
    ));
    for st in &snap.stages {
        if st.calls == 0 && st.wall_secs == 0.0 {
            continue;
        }
        lines.push(format!(
            " {:<26} | {:>9.4} | {:>9.4} | {:>6.2}% | {:>8}",
            st.label, st.wall_secs, st.busy_secs, st.percent_of_total, st.calls
        ));
    }
    let unattributed = (snap.total_wall_secs - snap.summed_stage_wall_secs).max(0.0);
    let pct_sum = if snap.total_wall_secs > 0.0 {
        100.0 * snap.summed_stage_wall_secs / snap.total_wall_secs
    } else {
        0.0
    };
    lines.push(format!(
        " Summed stages: {:.4} s ({:.2}%) | Total wall: {:.4} s | Unattributed: {:.4} s",
        snap.summed_stage_wall_secs, pct_sum, snap.total_wall_secs, unattributed
    ));
    let c = &snap.counters;
    lines.push(format!(
        " Counters: SCF cycles={} | ERI quartets total={} screened={} computed={}",
        c.scf_cycles, c.eri_quartets_total, c.eri_quartets_screened, c.eri_quartets_computed
    ));
    lines.push(format!(
        "           Grid pts={} batches={} | Grad evals={} | Matmuls={} (max_dim={})",
        c.grid_points, c.grid_batches, c.gradient_evaluations, c.matmul_count, c.matmul_max_dim
    ));
    if c.cuda_h2d_bytes > 0 || c.cuda_d2h_bytes > 0 {
        lines.push(format!(
            "           CUDA H2D={} B ({:.4} s) | D2H={} B ({:.4} s)",
            c.cuda_h2d_bytes, c.cuda_h2d_secs, c.cuda_d2h_bytes, c.cuda_d2h_secs
        ));
    }
    if c.eri_cache_bytes > 0 {
        lines.push(format!(
            "           ERI cache: used={} {:.2} MB ({} B), needed={} B, budget={} B, integrals={}, build={:.4} s, contract={:.3} ns/int/call",
            c.eri_cache_used,
            c.eri_cache_bytes as f64 / (1024.0 * 1024.0),
            c.eri_cache_bytes,
            c.eri_cache_needed_bytes,
            c.eri_cache_budget_bytes,
            c.eri_cache_integrals,
            c.eri_cache_build_secs,
            c.eri_cache_ns_per_integral_per_cycle
        ));
    }
    if c.ao_cache_total_batches > 0 {
        lines.push(format!(
            "           AO cache: used={} ({}/{} batches), needed={} B, budget={} B",
            c.ao_cache_used,
            c.ao_cache_cached_batches,
            c.ao_cache_total_batches,
            c.ao_cache_needed_bytes,
            c.ao_cache_budget_bytes
        ));
    }
    if let Some(xs) = &snap.xc_stats {
        lines.push(format!(
            "           XC stats: eval={} skipped={} | rho<1e-10:{} <1e-12:{} <1e-14:{} <1e-16:{} | subnorm ao={} in={} out={}",
            xs.points_evaluated,
            xs.points_skipped_cutoff,
            xs.rho_lt_1e10,
            xs.rho_lt_1e12,
            xs.rho_lt_1e14,
            xs.rho_lt_1e16,
            xs.ao_subnormals,
            xs.input_subnormals,
            xs.output_subnormals
        ));
    }
    if c.eri_cache_disabled_needed_bytes > 0 {
        lines.push(format!(
            "           ERI cache disabled: needs {}, budget {}",
            c.eri_cache_disabled_needed_bytes, c.eri_cache_disabled_budget_bytes
        ));
    }
    lines
}
