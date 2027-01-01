//! Shared job execution pipeline used by both the `openqc run` CLI and `--rpc` JSON-RPC 2.0 server.

use std::cell::RefCell;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

pub mod cost;
pub mod estimator;
pub mod log_stream;
pub mod progress;
pub mod qcschema;
pub mod resources;
pub mod sysinfo;
pub mod telemetry;

pub use log_stream::{StreamingLogWriter, write_file_atomic};
pub use progress::{GuiProgressState, ProgressPayload};
pub use resources::RuntimeResourceBudget;

/// Compute the empirical ωB97X-D dispersion energy (`Eh`) for a molecule directly
/// (used by `validation-runner` for `wb97xd_dispersion_ha` rows without toggling
/// `OPENQC_WB97XD_DISP` globally across parallel tests).
pub fn wb97xd_dispersion_energy_ha(mol: &Molecule) -> Result<f64> {
    let zs: Vec<u8> = mol.atoms.iter().map(|a| a.element.atomic_number).collect();
    let pos: Vec<[f64; 3]> = mol.atoms.iter().map(|a| a.position_bohr.0).collect();
    Ok(dft_core::compute_wb97xd_dispersion(&zs, &pos)?.energy_ha)
}

/// Export the molecular DFT quadrature grid points (`coords_bohr`) and `weights` as JSON.
#[must_use]
pub fn export_dft_grid_json(deck: &ParsedJobDeck) -> String {
    let grid = dft_core::MolecularGrid::build(&deck.molecule, deck.dft_grid);
    let coords_bohr: Vec<[f64; 3]> = grid.points.iter().map(|p| p.coords_bohr).collect();
    let weights: Vec<f64> = grid.points.iter().map(|p| p.weight).collect();
    serde_json::json!({
        "n_points": grid.points.len(),
        "coords_bohr": coords_bohr,
        "weights": weights,
    })
    .to_string()
}

/// Run converged DFT SCF for `deck` and export per-point `(rho, gamma, tau, weight, e_xc)` as JSON.
pub fn export_dft_xc_grid_json(
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
) -> Result<String> {
    let (functional, unrestricted) = match deck.method {
        CalculationMethod::Dft {
            functional,
            unrestricted,
        } => (functional, unrestricted),
        _ => {
            return Err(EngineError::UnsupportedFeature(
                "--export-xc-grid requires a DFT method".into(),
            ));
        }
    };
    let basis = load_deck_basis(deck, &deck.molecule)?;
    let mol_eff = molecule_with_ecps(&basis, &deck.molecule)?;
    let dft_cfg = DftConfig {
        functional,
        custom_xc: None,
        grid: deck.dft_grid,
        energy_tol: deck.scf_config.energy_tol,
        density_rms_tol: deck.scf_config.density_rms_tol,
        require_density_rms: deck.scf_config.require_density_rms,
        commutator_tol: deck.scf_config.commutator_tol,
        max_cycles: deck.scf_config.max_cycles,
        eri_threshold: deck.scf_config.eri_threshold,
        overlap_threshold: deck.scf_config.overlap_threshold,
        diis_subspace: deck.scf_config.diis_subspace,
        guess: deck.scf_config.guess,
        eri_cache_budget_bytes: deck.scf_config.eri_cache_budget_bytes,
        reuse_guess: None,
        ao_cache_budget_bytes: None,
        ao_screen_threshold: None,
        grid_ramp: false,
    };
    let cancel = AtomicBool::new(false);
    let dft = if unrestricted {
        run_uks_with_ext(
            &mol_eff,
            &basis,
            backend,
            &dft_cfg,
            None,
            Some(&cancel),
            |_| {},
        )?
    } else {
        run_rks_with_ext(
            &mol_eff,
            &basis,
            backend,
            &dft_cfg,
            None,
            Some(&cancel),
            |_| {},
        )?
    };
    let export =
        dft_core::export_dft_xc_grid_samples(&mol_eff, &basis, &dft, dft_cfg.grid, backend)?;
    serde_json::to_string(&export).map_err(|e| EngineError::Io(e.to_string()))
}

/// Export 1-electron/ECP diagnostic data (electrons, core charges removed, basis counts,
/// `S`, `T`, `V_ne`, `V_ecp` matrices, per-`l` `V_ecp` eigenvalues, ECP parameter table,
/// and full Hamiltonian eigenvalues) for `deck` as JSON (read-only).
pub fn export_ecp_diag_json(deck: &ParsedJobDeck) -> Result<String> {
    export_ecp_diag_json_with_channels(deck, None)
}

/// Export 1-electron/ECP diagnostic data with an optional ECP angular-momentum channel
/// filter (e.g. `Some(&[-1])` for local-only ablation). Export-only; does not alter SCF.
pub fn export_ecp_diag_json_with_channels(
    deck: &ParsedJobDeck,
    channel_filter: Option<&[i32]>,
) -> Result<String> {
    let mut basis = load_deck_basis(deck, &deck.molecule)?;
    if let Some(allowed) = channel_filter {
        for ecp in &mut basis.ecps {
            ecp.channels
                .retain(|c| allowed.contains(&i32::from(c.angular_momentum)));
        }
    }
    let mol_eff = molecule_with_ecps(&basis, &deck.molecule)?;
    let ints = compute_one_electron_integrals(&mol_eff, &basis)?;
    let n_electrons = mol_eff.total_electrons()?;
    let core_charge_removed_per_atom: Vec<f64> = mol_eff
        .atoms
        .iter()
        .map(|a| f64::from(a.element.atomic_number) - a.nuclear_charge)
        .collect();

    let mut basis_counts_per_am: std::collections::BTreeMap<String, usize> =
        std::collections::BTreeMap::new();
    let mut ao_indices_by_l: std::collections::BTreeMap<i32, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (sh_idx, sh) in basis.shells.iter().enumerate() {
        let label = match sh.angular_momentum.0 {
            0 => "S".to_string(),
            1 => "P".to_string(),
            2 => "D".to_string(),
            3 => "F".to_string(),
            4 => "G".to_string(),
            l => format!("L{l}"),
        };
        let n_fn = sh.n_functions();
        *basis_counts_per_am.entry(label).or_insert(0) += n_fn;
        let off = basis.shell_ao_offsets[sh_idx];
        let entry = ao_indices_by_l
            .entry(sh.angular_momentum.0 as i32)
            .or_default();
        for k in 0..n_fn {
            entry.push(off + k);
        }
    }

    let mut v_ecp_per_l_eigenvalues: std::collections::BTreeMap<String, Vec<f64>> =
        std::collections::BTreeMap::new();
    for (l_val, indices) in &ao_indices_by_l {
        let lbl = match l_val {
            0 => "S".to_string(),
            1 => "P".to_string(),
            2 => "D".to_string(),
            3 => "F".to_string(),
            4 => "G".to_string(),
            l => format!("L{l}"),
        };
        let m = indices.len();
        let mut s_sub = Matrix64::zeros(m, m);
        let mut v_sub = Matrix64::zeros(m, m);
        for (r, &ir) in indices.iter().enumerate() {
            for (c, &ic) in indices.iter().enumerate() {
                s_sub.set(r, c, ints.overlap.get(ir, ic));
                v_sub.set(r, c, ints.ecp.get(ir, ic));
            }
        }
        let orth_l = s_sub.build_orthogonalizer(1.0e-10)?;
        let v_orth = orth_l.x.transpose().matmul(&v_sub)?.matmul(&orth_l.x)?;
        let evals = v_orth.symmetric_eigh()?.eigenvalues;
        v_ecp_per_l_eigenvalues.insert(lbl, evals);
    }

    let ecp_parameters: Vec<Value> = basis
        .ecps
        .iter()
        .map(|ecp| {
            let mut chans: Vec<&basis_sets::EcpChannel> = ecp.channels.iter().collect();
            chans.sort_by_key(|c| c.angular_momentum);
            json!({
                "atom_index": ecp.atom_index,
                "n_core_electrons": ecp.n_core_electrons,
                "channels": chans.iter().map(|c| {
                    json!({
                        "angular_momentum": c.angular_momentum,
                        "terms": c.terms.iter().map(|t| {
                            json!({
                                "r_power": t.r_power,
                                "exponent": t.exponent,
                                "coefficient": t.coefficient,
                            })
                        }).collect::<Vec<_>>()
                    })
                }).collect::<Vec<_>>()
            })
        })
        .collect();

    let mat_to_rows = |m: &Matrix64| -> Vec<Vec<f64>> {
        (0..m.nrows())
            .map(|r| (0..m.ncols()).map(|c| m.get(r, c)).collect())
            .collect()
    };

    let s_eigenvalues = ints.overlap.symmetric_eigh()?.eigenvalues;
    let orth = ints.overlap.build_orthogonalizer(1.0e-10)?;
    let xt = orth.x.transpose();

    let mut h_no_ecp = Matrix64::zeros(ints.kinetic.nrows(), ints.kinetic.ncols());
    let mut h_with_ecp = Matrix64::zeros(ints.kinetic.nrows(), ints.kinetic.ncols());
    for r in 0..ints.kinetic.nrows() {
        for c in 0..ints.kinetic.ncols() {
            let tv = ints.kinetic.get(r, c) + ints.nuclear.get(r, c);
            h_no_ecp.set(r, c, tv);
            h_with_ecp.set(r, c, tv + ints.ecp.get(r, c));
        }
    }
    let h_no_ecp_orth = xt.matmul(&h_no_ecp)?.matmul(&orth.x)?;
    let h_with_ecp_orth = xt.matmul(&h_with_ecp)?.matmul(&orth.x)?;
    let h_no_ecp_eigenvalues = h_no_ecp_orth.symmetric_eigh()?.eigenvalues;
    let h_with_ecp_eigenvalues = h_with_ecp_orth.symmetric_eigh()?.eigenvalues;

    serde_json::to_string(&serde_json::json!({
        "n_electrons": n_electrons,
        "core_charge_removed_per_atom": core_charge_removed_per_atom,
        "basis_counts_per_am": basis_counts_per_am,
        "overlap_s": mat_to_rows(&ints.overlap),
        "kinetic_t": mat_to_rows(&ints.kinetic),
        "nuclear_v_ne": mat_to_rows(&ints.nuclear),
        "ecp_v_ecp": mat_to_rows(&ints.ecp),
        "s_eigenvalues": s_eigenvalues,
        "h_no_ecp_eigenvalues": h_no_ecp_eigenvalues,
        "h_with_ecp_eigenvalues": h_with_ecp_eigenvalues,
        "v_ecp_per_l_eigenvalues": v_ecp_per_l_eigenvalues,
        "ecp_parameters": ecp_parameters,
    }))
    .map_err(|e| EngineError::Io(e.to_string()))
}

use basis_sets::{
    BasisSet, default_aux_basis_for, load_builtin_aux_basis, load_builtin_basis,
    parse_gen_basis_and_ecp,
};
use compute_backend::{BackendRequest, ComputeBackend, GpuTelemetry};
use correlation_methods::{
    TddftMode, run_casscf, run_cis, run_df_rmp2, run_rhf_ccsd, run_rmp2, run_tddft, run_uhf_ccsd,
    run_ump2,
};
use dft_core::{
    DftConfig, DftResult, compute_rks_nmr_shielding_giao, run_rks_with_artifacts_and_df,
    run_rks_with_ext, run_uks_with_artifacts, run_uks_with_ext,
};
use geometry_optimizer::{
    OptConfig, OptStepRecord, optimize_geometry, optimize_mod_redundant, optimize_ts,
    qst_initial_guess, run_coordinate_scan, run_irc,
};
use gradients::{
    NuclearGradient, dft_gradient_with_artifacts, rhf_gradient, rmp2_gradient, rohf_gradient,
    uhf_gradient,
};
use input_parser::{CalculationMethod, DensityFittingMode, EspChargeKind, JobKind, ParsedJobDeck};
use linear_algebra::Matrix64;
use molecular_integrals::{
    DEFAULT_DF_METRIC_CUTOFF, DEFAULT_DF_SCHWARZ_TOL, DfIntegrals, compute_one_electron_integrals,
};
use molecule_model::Molecule;
use output_writer::{
    CubeGridQuality, CubeKind, EspGridKind, NativeCheckpoint, append_anharmonic_section,
    append_casscf_section, append_ccsd_section, append_cis_section, append_esp_charges_section,
    append_fchk_freq_section, append_fchk_gradient_section, append_freq_section,
    append_gradient_section, append_irc_section, append_mp2_section, append_nbo_section,
    append_nmr_section, append_opt_section, append_raman_section, append_scan_section,
    append_smd_section, append_ts_section, compute_esp_charges, format_fchk, format_fchk_dft,
    format_fchk_rohf, format_fchk_uhf, format_log, format_log_dft, format_log_rohf, format_log_uhf,
    rewrite_orientations, set_fchk_job_type,
};
use quantum_types::{EngineError, ExternalPotential, Result};
use scf_core::{
    DEFAULT_CPHF_MAG_TOL, RhfResult, RohfConfig, ScfCycleRecord, UhfConfig, compute_nbo_analysis,
    compute_nmr_shielding, compute_static_polarizability, run_rhf_with_ext,
    run_rhf_with_ext_and_df, run_rohf_with_ext, run_uhf_with_ext,
};
use serde_json::{Value, json};
use solvation::{PcmKind, PcmSolver, SmdSolventDescriptors, evaluate_smd_cds, smd_cds_gradient};
use vibrations::{
    FreqConfig, compute_anharmonic_vpt2, compute_frequencies, compute_raman_spectrum,
};

/// Cumulative live execution counters for SCF, optimization, Hessian, and IRC progress.
#[derive(Debug, Clone, Default)]
pub struct LiveCounters {
    pub opt_step: usize,
    pub max_opt_steps: Option<usize>,
    pub scf_cycle: usize,
    pub max_scf_cycles: Option<usize>,
    pub cumulative_scf_cycles: usize,
    pub hessian_disp: usize,
    pub total_hessian_disps: Option<usize>,
    pub irc_point: usize,
    pub elapsed_secs: f64,
}

/// Live progress telemetry emitted during execution.
pub enum ProgressEvent<'a> {
    ScfCycle(&'a ScfCycleRecord),
    OptStep(&'a OptStepRecord),
    Stage(&'a str),
    Counters(&'a LiveCounters),
    Progress(ProgressPayload),
}

/// Execution options controlling streaming `.log` output, atomic checkpoints, and stdout mirroring.
#[derive(Debug, Clone, Default)]
pub struct ExecutionOptions {
    pub log_path: Option<std::path::PathBuf>,
    pub ochk_path: Option<std::path::PathBuf>,
    pub fchk_path: Option<std::path::PathBuf>,
    pub echo_stdout: bool,
    pub job_id: Option<u64>,
}

/// Cooperative cancellation & pause controls (`Pause`, `Pause @Next Link`, `Kill`).
#[derive(Debug, Default)]
pub struct ExecutionControl {
    pub cancel: AtomicBool,
    pub pause: AtomicBool,
    pub pause_next_step: AtomicBool,
}

impl ExecutionControl {
    pub fn wait_if_paused(&self, at_step_boundary: bool) -> Result<()> {
        if at_step_boundary && self.pause_next_step.swap(false, Ordering::SeqCst) {
            self.pause.store(true, Ordering::SeqCst);
        }
        while self.pause.load(Ordering::Relaxed) {
            if self.cancel.load(Ordering::Relaxed) {
                return Err(EngineError::Cancelled);
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        if self.cancel.load(Ordering::Relaxed) {
            return Err(EngineError::Cancelled);
        }
        Ok(())
    }
}

static LATEST_STAGE_TIMINGS: std::sync::Mutex<
    Option<quantum_types::stage_timers::StageTimingsSnapshot>,
> = std::sync::Mutex::new(None);

fn set_latest_stage_timings(snap: quantum_types::stage_timers::StageTimingsSnapshot) {
    if let Ok(mut guard) = LATEST_STAGE_TIMINGS.lock() {
        *guard = Some(snap);
    }
}

/// Return the [`StageTimingsSnapshot`] recorded for the most recently completed multi-step job.
pub fn latest_stage_timings() -> Option<quantum_types::stage_timers::StageTimingsSnapshot> {
    LATEST_STAGE_TIMINGS.lock().ok().and_then(|g| g.clone())
}

/// Complete artifact bundle produced by executing a parsed input deck.
pub struct ExecutedJob {
    pub total_energy_ha: f64,
    pub log_text: String,
    pub fchk_text: Option<String>,
    pub checkpoint: Option<NativeCheckpoint>,
    pub json_payload: Value,
    pub summary_line: String,
    pub n_cycles: usize,
    pub gpu_telemetry: Option<GpuTelemetry>,
    pub final_molecule: Molecule,
    pub gradient_au: Option<Vec<[f64; 3]>>,
    pub telemetry_lines: Vec<String>,
    pub telemetry_json: Option<Value>,
    pub streamed_to_log: bool,
}

/// Parse backend name (`auto`, `cpu`, `cuda`, `cuda-required`) cleanly.
pub fn parse_backend_request(name: &str) -> Result<BackendRequest> {
    match name.trim().to_ascii_lowercase().as_str() {
        "" | "auto" => Ok(BackendRequest::Auto),
        "cpu" => Ok(BackendRequest::Cpu),
        "cuda" => Ok(BackendRequest::Cuda),
        "cuda-required" | "gpu-mandatory" | "mandatory" => Ok(BackendRequest::CudaRequired),
        other => Err(EngineError::UnsupportedFeature(format!(
            "unknown backend '{other}' (expected: auto, cpu, cuda, cuda-required)"
        ))),
    }
}

/// Execute a multi-step (`--Link1--`) calculation sequence starting from 0-based `start_step`.
pub fn execute_multi_step_deck(
    steps: &[ParsedJobDeck],
    start_step: usize,
    backend: &dyn ComputeBackend,
    ctrl: Option<&ExecutionControl>,
    on_progress: &mut (dyn FnMut(ProgressEvent<'_>) + Send),
) -> Result<ExecutedJob> {
    execute_multi_step_deck_with_options(
        steps,
        start_step,
        backend,
        ctrl,
        &ExecutionOptions::default(),
        on_progress,
    )
}

/// Execute a multi-step (`--Link1--`) calculation with streaming `.log` output and atomic checkpoints.
pub fn execute_multi_step_deck_with_options(
    steps: &[ParsedJobDeck],
    start_step: usize,
    backend: &dyn ComputeBackend,
    ctrl: Option<&ExecutionControl>,
    opts: &ExecutionOptions,
    on_progress: &mut (dyn FnMut(ProgressEvent<'_>) + Send),
) -> Result<ExecutedJob> {
    if steps.is_empty() || start_step >= steps.len() {
        return Err(EngineError::InvalidGeometry(
            "invalid --Link1-- step index or empty step list".into(),
        ));
    }
    quantum_types::clear_global_cancel();
    quantum_types::stage_timers::reset();
    let cancel_flag = ctrl.map(|c| &c.cancel);
    let exec_t0 = std::time::Instant::now();
    let job_id = opts.job_id.unwrap_or(1);
    let backend_label = format!("{:?}", backend.capabilities().backend);
    let (budget, tel_handle) = {
        let _io =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::IoAndLogging);
        let budget = RuntimeResourceBudget::from_deck_and_backend(&steps[start_step], backend);
        let requested_nproc = Some(budget.effective_threads as u32);
        let tel_handle = telemetry::spawn_job_telemetry_sampler(
            job_id,
            steps[start_step].title.clone(),
            "OpenQC".to_string(),
            backend_label.clone(),
            Some(std::process::id()),
            requested_nproc,
        );
        (budget, tel_handle)
    };

    let log_writer = {
        let _io =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::IoAndLogging);
        match &opts.log_path {
            Some(lp) => {
                let lw = StreamingLogWriter::create(lp, opts.echo_stdout)?;
                let caps = backend.capabilities();
                lw.write_line(
                    "========================================================================",
                );
                lw.write_line(format!(
                    " OpenQC v{} -- Independent Open-Source Quantum Chemistry Engine",
                    env!("CARGO_PKG_VERSION")
                ));
                lw.write_line(format!(
                    " Backend: {:?} ({}) | Threads: {} | MemBudget: {:.1} MB | FP64: {}",
                    caps.backend,
                    caps.device_name,
                    budget.effective_threads,
                    budget.effective_ram_bytes as f64 / (1024.0 * 1024.0),
                    caps.supports_fp64
                ));
                lw.write_line(
                    "========================================================================",
                );
                lw.write_line(format!(" # {}", steps[start_step].route_line));
                lw.write_line(format!("Title:      {}", steps[start_step].title));
                lw.write_line(format!("Route:      # {}", steps[start_step].route_line));
                let scf_cfg = &steps[start_step].scf_config;
                let rms_str = if scf_cfg.require_density_rms {
                    format!("{:.1e}", scf_cfg.density_rms_tol)
                } else {
                    "off".to_string()
                };
                let comm_str = scf_cfg
                    .commutator_tol
                    .map_or_else(|| "off".to_string(), |v| format!("{v:.1e}"));
                lw.write_line(format!(
                    "SCF Criteria: |dE| < {:.1e} Eh | RMS(dP) < {} | max|[F,D]| < {} | MaxCycles = {}",
                    scf_cfg.energy_tol, rms_str, comm_str, scf_cfg.max_cycles
                ));
                if let Some(banner) = input_parser::format_experimental_banner(&steps[start_step]) {
                    lw.write_line(format!(" {banner}"));
                }
                if matches!(
                    steps[start_step].method,
                    CalculationMethod::Dft {
                        functional: dft_core::XcFunctional::Wb97xd,
                        ..
                    }
                ) {
                    lw.write_line(
                        " wB97X-D: exchange-correlation part only; the empirical dispersion term is NOT included",
                    );
                }
                if steps[start_step].nmr {
                    lw.write_line(
                        " Note: NMR shielding uses HF GIAO (pending external PySCF validation).",
                    );
                    if steps[start_step].nmr_giao_requested {
                        lw.write_line(
                            " Note: NMR=GIAO selected (pending external PySCF validation).",
                        );
                    }
                }
                lw.flush();
                if caps.backend != compute_backend::BackendKind::CpuReference
                    && matches!(
                        steps[start_step].method,
                        CalculationMethod::Dft { .. } | CalculationMethod::Tddft { .. }
                    )
                {
                    lw.write_line(
                        " Note: DFT XC evaluation runs on CPU (per-batch GPU XC transfers disabled).",
                    );
                }
                Some(lw)
            }
            None => None,
        }
    };

    let mut counters = LiveCounters {
        max_scf_cycles: Some(steps[start_step].scf_config.max_cycles),
        ..Default::default()
    };

    let mut combined_log = String::new();
    let mut last_job: Option<ExecutedJob> = None;

    let step_result: Result<()> = budget.run_in_thread_pool(|| {
        for (rel_idx, raw_step) in steps.iter().enumerate().skip(start_step) {
            if let Some(c) = ctrl {
                c.wait_if_paused(true)?;
            }
            let stage_msg = format!(
                "Executing --Link1-- Step {}/{} ({})",
                rel_idx + 1,
                steps.len(),
                raw_step.title
            );
            on_progress(ProgressEvent::Stage(&stage_msg));
            if let Some(lw) = &log_writer {
                if rel_idx > start_step {
                    lw.write_line("------------------------------------------------------------");
                }
                lw.write_line(format!("==> {stage_msg}"));
                lw.flush();
            }

            let mut step_deck = raw_step.clone();
            if rel_idx > start_step
                && step_deck.geom_from_checkpoint
                && let Some(prev) = &last_job
            {
                step_deck.molecule = prev.final_molecule.clone();
            }

            // Fast pre-SCF estimate check when system is large or OPENQC_MAX_EST_HOURS is set
            let check_est = step_deck.molecule.atoms.len() >= 35
                || std::env::var_os("OPENQC_MAX_EST_HOURS")
                    .is_some_and(|v| !v.is_empty() && v != "0");
            if check_est && let Ok(est) = estimator::estimate_job(&step_deck, &budget, false, None)
            {
                if est.per_scf_cycle_secs > 300.0 || est.exceeds_memory_budget {
                    let msg = format!(
                        " Pre-SCF estimate: ~{:.1} min/cycle | peak RAM {:.2} GB (budget {:.2} GB) | SP ~{}",
                        est.per_scf_cycle_secs / 60.0,
                        est.peak_memory_bytes as f64 / 1_073_741_824.0,
                        est.memory_budget_bytes as f64 / 1_073_741_824.0,
                        quantum_types::heartbeat::format_hms(est.sp_total_secs)
                    );
                    if let Some(lw) = &log_writer {
                        lw.write_line(msg);
                        for w in &est.warnings {
                            lw.write_line(format!(" WARNING: {w}"));
                        }
                        lw.flush();
                    }
                }
                estimator::enforce_max_est_hours(&est)?;
            }

            counters.max_scf_cycles = Some(step_deck.scf_config.max_cycles);
            let max_scf = step_deck.scf_config.max_cycles;
            let scf_target = step_deck
                .scf_config
                .commutator_tol
                .unwrap_or(step_deck.scf_config.energy_tol);
            let stage_idx = rel_idx - start_step + 1;
            let stage_cnt = steps.len() - start_step;
            let mut scf_tracker = progress::ScfProgressTracker::default();
            let mut last_cyc_t = std::time::Instant::now();
            let log_scf_cycles = match std::env::var("OPENQC_LOG_SCF_CYCLES").ok().as_deref() {
                Some("1") => true,
                Some("0") => false,
                _ => !matches!(
                    step_deck.job_kind,
                    JobKind::Freq { .. } | JobKind::Scan { .. } | JobKind::Irc { .. }
                ),
            };
            let mut stream_progress = |ev: ProgressEvent<'_>| {
                counters.elapsed_secs = exec_t0.elapsed().as_secs_f64();
                let mut extra_progress: Option<ProgressPayload> = None;
                match &ev {
                    ProgressEvent::ScfCycle(cyc) => {
                        counters.scf_cycle = cyc.cycle;
                        counters.cumulative_scf_cycles += 1;
                        if cyc.cycle == 1 {
                            scf_tracker = progress::ScfProgressTracker::default();
                        }
                        let now = std::time::Instant::now();
                        let s_per_cyc = now.duration_since(last_cyc_t).as_secs_f64().max(0.0);
                        last_cyc_t = now;
                        let err = if step_deck.scf_config.commutator_tol.is_some()
                            && cyc.max_diis_error.is_finite()
                            && cyc.max_diis_error > 0.0
                        {
                            cyc.max_diis_error
                        } else {
                            cyc.delta_energy_ha.abs()
                        };
                        let (conv_pct, est_left, est_secs) =
                            scf_tracker.record(cyc.cycle, max_scf, err, scf_target, s_per_cyc);
                        let line = progress::format_scf_line(
                            cyc.cycle,
                            max_scf,
                            cyc.total_energy_ha,
                            cyc.delta_energy_ha,
                            cyc.rms_density_change,
                            Some(cyc.max_diis_error),
                            conv_pct,
                            s_per_cyc,
                            est_left,
                            est_secs,
                        );
                        if log_scf_cycles && let Some(lw) = &log_writer {
                            let _io = quantum_types::stage_timers::scope(
                                quantum_types::stage_timers::Stage::IoAndLogging,
                            );
                            lw.write_line(format!("  {line}"));
                        }
                        extra_progress = Some(ProgressPayload {
                            stage: "SCF".into(),
                            stage_index: stage_idx,
                            stage_count: stage_cnt,
                            index: cyc.cycle,
                            total: Some(max_scf),
                            fraction: Some((f64::from(conv_pct) / 100.0).clamp(0.0, 1.0)),
                            eta_secs: est_secs,
                            message: line,
                        });
                    }
                    ProgressEvent::OptStep(step) => {
                        counters.opt_step = step.step;
                        let max_opt = counters.max_opt_steps.unwrap_or(50);
                        let conv_cnt = usize::from(step.converged) * 4;
                        let line = progress::format_opt_line(
                            step.step,
                            max_opt,
                            step.energy_ha,
                            step.max_force,
                            step.rms_force,
                            0.0,
                            conv_cnt,
                        );
                        if let Some(lw) = &log_writer {
                            lw.write_line(format!("  {line}"));
                            lw.fsync();
                        }
                        extra_progress = Some(ProgressPayload {
                            stage: "Opt".into(),
                            stage_index: stage_idx,
                            stage_count: stage_cnt,
                            index: step.step,
                            total: Some(max_opt),
                            fraction: None,
                            eta_secs: None,
                            message: line,
                        });
                    }
                    ProgressEvent::Stage(msg) => {
                        let banner = progress::format_stage_banner(
                            stage_idx,
                            stage_cnt,
                            msg,
                            None,
                            counters.elapsed_secs,
                            None,
                        );
                        if let Some(lw) = &log_writer {
                            lw.write_line(banner.clone());
                            lw.flush();
                        }
                        extra_progress = Some(ProgressPayload {
                            stage: (*msg).to_string(),
                            stage_index: stage_idx,
                            stage_count: stage_cnt,
                            index: stage_idx,
                            total: Some(stage_cnt),
                            fraction: None,
                            eta_secs: None,
                            message: banner,
                        });
                    }
                    ProgressEvent::Counters(_) | ProgressEvent::Progress(_) => {}
                }
                on_progress(ev);
                if let Some(p) = extra_progress {
                    on_progress(ProgressEvent::Progress(p));
                }
                on_progress(ProgressEvent::Counters(&counters));
            };

            let hb_events: std::sync::Arc<
                std::sync::Mutex<Vec<quantum_types::heartbeat::HeartbeatEvent>>,
            > = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
            let hb_lw = log_writer.as_ref().map(|lw| lw.line_sender());
            let hb_cap = std::sync::Arc::clone(&hb_events);
            let hb_guard = quantum_types::heartbeat::install_heartbeat_sink(Some(
                std::sync::Arc::new(move |ev| {
                    if let Some(ref lw) = hb_lw {
                        let emit = ev.phase == "progress"
                            || ev.message.contains("Cycle 1 in progress")
                            || ev.elapsed_secs >= 0.5
                            || (ev.phase == "start" && ev.stage != "Diagonalization");
                        if emit {
                            lw.write_line(ev.message.clone());
                            if ev.phase == "progress" {
                                lw.flush();
                            }
                        }
                    }
                    if let Ok(mut q) = hb_cap.lock() {
                        q.push(ev.clone());
                    }
                }),
            ));
            let job = execute_deck_with_control(
                &step_deck,
                backend,
                ctrl,
                cancel_flag,
                &mut stream_progress,
            )?;
            drop(hb_guard);
            if let Ok(drained) = hb_events.lock() {
                for ev in drained.iter() {
                    on_progress(ProgressEvent::Progress(ProgressPayload {
                        stage: ev.stage.clone(),
                        stage_index: stage_idx,
                        stage_count: stage_cnt,
                        index: ev.done as usize,
                        total: ev.total.map(|t| t as usize),
                        fraction: ev.fraction,
                        eta_secs: ev.eta_secs,
                        message: ev.message.clone(),
                    }));
                }
            }

            if let (Some(op), Some(chk)) = (&opts.ochk_path, &job.checkpoint)
                && let Ok(json_bytes) = serde_json::to_vec_pretty(chk)
            {
                let _ = write_file_atomic(op, &json_bytes);
            }

            if !combined_log.is_empty() {
                combined_log
                    .push_str("\n------------------------------------------------------------\n");
                combined_log.push_str(&format!("--Link1-- Step {}/{}\n", rel_idx + 1, steps.len()));
            }
            combined_log.push_str(&job.log_text);
            if let Some(lw) = &log_writer {
                lw.write_block(&job.log_text);
                lw.fsync();
            }
            last_job = Some(job);
        }
        Ok(())
    });

    let status_label = match &step_result {
        Ok(()) => "Completed".to_string(),
        Err(EngineError::Cancelled) => "Cancelled".to_string(),
        Err(_) if cancel_flag.is_some_and(|f| f.load(Ordering::Relaxed)) => "Cancelled".to_string(),
        Err(_) => "Failed".to_string(),
    };
    let wall_secs = exec_t0.elapsed().as_secs_f64();
    let completed_telemetry = {
        let _io =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::IoAndLogging);
        let tel = Some(telemetry::finalize_telemetry_now(
            &tel_handle,
            &status_label,
            wall_secs,
            Some(std::process::id()),
        ));
        if let Some(peak_bytes) = telemetry::current_peak_process_ram_bytes() {
            quantum_types::stage_timers::record_peak_memory_bytes(peak_bytes);
        } else if let Some(t) = &tel
            && let Some(mb) = t.report.peak_process_ram_mb
        {
            quantum_types::stage_timers::record_peak_memory_bytes((mb * 1_048_576.0) as u64);
        }
        tel
    };
    let stage_snap = quantum_types::stage_timers::snapshot(exec_t0.elapsed().as_nanos() as u64);
    let stage_lines = quantum_types::stage_timers::format_stage_timings_lines(&stage_snap);
    set_latest_stage_timings(stage_snap);

    if let Err(err) = step_result {
        if let Some(lw) = log_writer {
            if matches!(err, EngineError::Cancelled)
                || cancel_flag.is_some_and(|f| f.load(Ordering::Relaxed))
            {
                lw.write_line(format!(
                    "\nJob cancelled by user (Opt steps: {}, Cumulative SCF cycles: {}, Elapsed: {:.3} s).",
                    counters.opt_step, counters.cumulative_scf_cycles, wall_secs
                ));
            } else {
                lw.write_line(format!(
                    "\nError termination of OpenQC: {err} (Opt steps: {}, Cumulative SCF cycles: {}, Elapsed: {:.3} s).",
                    counters.opt_step, counters.cumulative_scf_cycles, wall_secs
                ));
            }
            if let Some(tel) = &completed_telemetry {
                for line in &tel.lines {
                    lw.write_line(line);
                }
            }
            for line in &stage_lines {
                lw.write_line(line);
            }
            lw.finish();
        }
        return Err(err);
    }

    let mut final_job =
        last_job.ok_or_else(|| EngineError::Numerical("no steps executed".into()))?;
    final_job.streamed_to_log = log_writer.is_some();
    if let Some(lw) = &log_writer {
        lw.write_line(format!(
            "\nExecution Totals: Opt steps = {} | Cumulative SCF cycles = {} | Elapsed = {:.3} s",
            counters.opt_step, counters.cumulative_scf_cycles, wall_secs
        ));
    }
    if let Some(ref tel) = completed_telemetry {
        if !combined_log.ends_with('\n') {
            combined_log.push('\n');
        }
        let mut all_tel_lines = tel.lines.clone();
        all_tel_lines.extend(stage_lines);
        for line in &all_tel_lines {
            combined_log.push_str(line);
            combined_log.push('\n');
            if let Some(lw) = &log_writer {
                lw.write_line(line);
            }
        }
        final_job.telemetry_lines = all_tel_lines;
        final_job.telemetry_json = completed_telemetry
            .as_ref()
            .map(|t| telemetry::telemetry_to_json(&t.report));
    }
    if let Some(lw) = log_writer {
        lw.finish();
    }
    final_job.log_text = combined_log;
    Ok(final_job)
}

/// Execute any supported OpenQC calculation (`SP`, `Force`, `Opt`, `Freq`, `OptFreq`)
/// while streaming SCF and optimization progress callbacks and checking cooperative cancellation.
pub fn execute_deck(
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    cancel: Option<&AtomicBool>,
    on_progress: &mut (dyn FnMut(ProgressEvent<'_>) + Send),
) -> Result<ExecutedJob> {
    execute_deck_with_control(deck, backend, None, cancel, on_progress)
}

fn execute_deck_with_control(
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    ctrl: Option<&ExecutionControl>,
    cancel: Option<&AtomicBool>,
    on_progress: &mut (dyn FnMut(ProgressEvent<'_>) + Send),
) -> Result<ExecutedJob> {
    let wait_ctrl = |boundary: bool| -> Result<()> {
        if let Some(c) = ctrl {
            c.wait_if_paused(boundary)?;
        } else if cancel.is_some_and(|f| f.load(Ordering::Relaxed)) {
            return Err(EngineError::Cancelled);
        }
        Ok(())
    };
    wait_ctrl(true)?;

    if !matches!(deck.job_kind, JobKind::SinglePoint) {
        let basis = load_deck_basis(deck, &deck.molecule)?;
        if !basis.ecps.is_empty() {
            return Err(EngineError::UnsupportedFeature(
                "ECP nuclear derivatives are not wired into gradients, Opt, Freq, Scan, TS, or IRC yet; only ECP single-point energies are supported"
                    .to_string(),
            ));
        }
    }

    let mut executed = if quantum_types::heartbeat::stop_after_cycles_limit().is_some()
        && matches!(
            deck.job_kind,
            JobKind::Force | JobKind::Opt { .. } | JobKind::OptFreq { .. } | JobKind::Freq { .. }
        ) {
        let eval = evaluate_single_point(
            &deck.molecule,
            deck,
            backend,
            false,
            cancel,
            ctrl,
            on_progress,
        )?;
        let summary_line = format!(
            "Normal termination of OpenQC: {} ({:.12} Eh)",
            eval.summary_label, eval.energy_ha
        );
        Ok(ExecutedJob {
            total_energy_ha: eval.energy_ha,
            log_text: eval.log_text,
            fchk_text: eval.fchk_text,
            checkpoint: eval.checkpoint,
            json_payload: eval.json_payload,
            summary_line,
            n_cycles: eval.n_cycles,
            gpu_telemetry: backend.gpu_telemetry(),
            final_molecule: deck.molecule.clone(),
            gradient_au: None,
            telemetry_lines: Vec::new(),
            telemetry_json: None,
            streamed_to_log: false,
        })
    } else {
        match deck.job_kind {
            JobKind::SinglePoint | JobKind::Force => {
                let need_grad = matches!(deck.job_kind, JobKind::Force);
                let mut eval = evaluate_single_point(
                    &deck.molecule,
                    deck,
                    backend,
                    need_grad,
                    cancel,
                    ctrl,
                    on_progress,
                )?;
                let mut log_text = eval.log_text;
                let grad_vecs = eval
                    .gradient
                    .as_ref()
                    .map(|g| g.gradient_ha_per_bohr.clone());
                if let Some(g) = &eval.gradient {
                    append_gradient_section(&mut log_text, &deck.molecule, g);
                    if let Some(ref mut ft) = eval.fchk_text {
                        append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                    }
                }
                let summary_line = format!(
                    "Normal termination of OpenQC: {} ({:.12} Eh)",
                    eval.summary_label, eval.energy_ha
                );
                Ok(ExecutedJob {
                    total_energy_ha: eval.energy_ha,
                    log_text,
                    fchk_text: eval.fchk_text,
                    checkpoint: eval.checkpoint,
                    json_payload: eval.json_payload,
                    summary_line,
                    n_cycles: eval.n_cycles,
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: deck.molecule.clone(),
                    gradient_au: grad_vecs,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::Opt { tight } => {
                ensure_gradient_supported(deck)?;
                let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
                let cb = RefCell::new(on_progress);
                let prev_guess: RefCell<Option<scf_core::OrbitalReuseGuess>> = RefCell::new(None);
                let scf_cycles_acc: RefCell<(usize, usize)> = RefCell::new((0, 0));
                let eval_fn = |mol: &Molecule| {
                    wait_ctrl(false)?;
                    let mut guard = cb.borrow_mut();
                    let guess_ref = prev_guess.borrow().clone();
                    let ev = evaluate_single_point_with_options(
                        mol,
                        deck,
                        backend,
                        true,
                        false,
                        cancel,
                        ctrl,
                        *guard,
                        guess_ref.as_ref(),
                    )?;
                    {
                        let mut acc = scf_cycles_acc.borrow_mut();
                        acc.0 += ev.n_cycles;
                        acc.1 += 1;
                    }
                    if ev.reuse_guess.is_some() {
                        *prev_guess.borrow_mut() = ev.reuse_guess.clone();
                    }
                    let g = ev.gradient.ok_or_else(|| {
                        EngineError::Numerical("missing analytical gradient in Opt".into())
                    })?;
                    Ok((ev.energy_ha, g))
                };
                let step_cb = |step: &OptStepRecord| {
                    let _ = wait_ctrl(true);
                    let mut guard = cb.borrow_mut();
                    (*guard)(ProgressEvent::OptStep(step));
                };
                let opt = if deck.mod_redundant.is_empty() {
                    optimize_geometry(&deck.molecule, &opt_cfg, eval_fn, step_cb)?
                } else {
                    optimize_mod_redundant(
                        &deck.molecule,
                        &deck.mod_redundant,
                        &opt_cfg,
                        eval_fn,
                        step_cb,
                    )?
                };
                let final_guess = prev_guess.borrow().clone();
                let mut final_eval = evaluate_single_point_with_guess(
                    &opt.final_molecule,
                    deck,
                    backend,
                    true,
                    cancel,
                    ctrl,
                    *cb.borrow_mut(),
                    final_guess.as_ref(),
                )?;
                let (tot_scf, n_pts) = *scf_cycles_acc.borrow();
                let mean_scf = if n_pts > 0 {
                    tot_scf as f64 / n_pts as f64
                } else {
                    0.0
                };
                if let Some(ref mut chk) = final_eval.checkpoint {
                    chk.opt_steps = opt.steps.clone();
                }
                let mut log_text = final_eval.log_text;
                let grad_vecs = final_eval
                    .gradient
                    .as_ref()
                    .map(|g| g.gradient_ha_per_bohr.clone());
                if let Some(g) = &final_eval.gradient {
                    append_gradient_section(&mut log_text, &opt.final_molecule, g);
                    if let Some(ref mut ft) = final_eval.fchk_text {
                        append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                    }
                }
                append_opt_section(&mut log_text, &opt);
                log_text.push_str(&format!(
                "Orbital guess reuse ({}): {n_pts} points, {tot_scf} SCF cycles (mean {mean_scf:.2}/point)\n",
                if scf_core::guess_reuse_enabled() { "enabled" } else { "disabled" }
            ));
                let payload = json!({
                    "job": "Opt",
                    "converged": opt.converged,
                    "final_energy_ha": opt.final_energy_ha,
                    "steps": opt.steps,
                    "final_gradient": opt.final_gradient,
                    "final_molecule": opt.final_molecule,
                    "mean_scf_cycles_per_point": mean_scf,
                });
                let summary_line = format!(
                    "Normal termination of OpenQC: Opt {} ({} steps, E={:.12} Eh)",
                    if opt.converged {
                        "converged"
                    } else {
                        "stopped"
                    },
                    opt.steps.len(),
                    opt.final_energy_ha,
                );
                Ok(ExecutedJob {
                    total_energy_ha: opt.final_energy_ha,
                    log_text,
                    fchk_text: final_eval.fchk_text,
                    checkpoint: final_eval.checkpoint,
                    json_payload: payload,
                    summary_line,
                    n_cycles: opt.steps.len(),
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: opt.final_molecule,
                    gradient_au: grad_vecs,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::Freq { symmetry_number } => {
                ensure_gradient_supported(deck)?;
                let mut eval0 = evaluate_single_point(
                    &deck.molecule,
                    deck,
                    backend,
                    true,
                    cancel,
                    ctrl,
                    on_progress,
                )?;
                let ref_guess = eval0.reuse_guess.clone();
                let scf_cycles_acc: RefCell<(usize, usize)> = RefCell::new((eval0.n_cycles, 1));
                let fcfg = FreqConfig {
                    symmetry_number,
                    ..Default::default()
                };
                let cb = RefCell::new(on_progress);
                let freq = compute_frequencies(&deck.molecule, eval0.energy_ha, &fcfg, |mol| {
                    wait_ctrl(false)?;
                    let ev = evaluate_single_point_with_options(
                        mol,
                        deck,
                        backend,
                        true,
                        false,
                        cancel,
                        ctrl,
                        *cb.borrow_mut(),
                        ref_guess.as_ref(),
                    )?;
                    {
                        let mut acc = scf_cycles_acc.borrow_mut();
                        acc.0 += ev.n_cycles;
                        acc.1 += 1;
                    }
                    let g = ev.gradient.ok_or_else(|| {
                        EngineError::Numerical("missing analytical gradient in Freq".into())
                    })?;
                    Ok((g, ev.dipole_au))
                })?;
                let (tot_scf, n_pts) = *scf_cycles_acc.borrow();
                let mean_scf = if n_pts > 0 {
                    tot_scf as f64 / n_pts as f64
                } else {
                    0.0
                };
                if let Some(ref mut chk) = eval0.checkpoint {
                    chk.frequency_result = Some(freq.clone());
                }
                let mut log_text = eval0.log_text;
                let grad_vecs = eval0
                    .gradient
                    .as_ref()
                    .map(|g| g.gradient_ha_per_bohr.clone());
                if let Some(g) = &eval0.gradient {
                    append_gradient_section(&mut log_text, &deck.molecule, g);
                    if let Some(ref mut ft) = eval0.fchk_text {
                        append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                    }
                }
                append_freq_section(&mut log_text, &deck.molecule, &freq);
                log_text.push_str(&format!(
                "Orbital guess reuse ({}): {n_pts} points, {tot_scf} SCF cycles (mean {mean_scf:.2}/point)\n",
                if scf_core::guess_reuse_enabled() { "enabled" } else { "disabled" }
            ));
                if let Some(ref mut ft) = eval0.fchk_text {
                    append_fchk_freq_section(ft, &deck.molecule, &freq);
                }
                let mut payload =
                    serde_json::to_value(&freq).map_err(|e| EngineError::Io(e.to_string()))?;
                payload["mean_scf_cycles_per_point"] = json!(mean_scf);
                if deck.raman {
                    let ram = compute_raman_spectrum(&deck.molecule, &freq, 0.005, |mol| {
                        wait_ctrl(false)?;
                        eval_static_polarizability_for_deck(
                            mol,
                            deck,
                            backend,
                            cancel,
                            ctrl,
                            *cb.borrow_mut(),
                        )
                    })?;
                    append_raman_section(&mut log_text, &ram);
                    payload["raman"] =
                        serde_json::to_value(&ram).map_err(|e| EngineError::Io(e.to_string()))?;
                }
                if deck.anharmonic {
                    let anh = compute_anharmonic_vpt2(&deck.molecule, &freq, |mol| {
                        wait_ctrl(false)?;
                        let ev = evaluate_single_point(
                            mol,
                            deck,
                            backend,
                            true,
                            cancel,
                            ctrl,
                            *cb.borrow_mut(),
                        )?;
                        ev.gradient
                            .ok_or_else(|| EngineError::Numerical("missing grad in VPT2".into()))
                    })?;
                    append_anharmonic_section(&mut log_text, &anh);
                    payload["anharmonic"] =
                        serde_json::to_value(&anh).map_err(|e| EngineError::Io(e.to_string()))?;
                }
                let summary_line = format!(
                    "Normal termination of OpenQC: Freq ({} modes, ZPE={:.6} Eh)",
                    freq.modes.len(),
                    freq.thermochemistry.zero_point_energy_ha
                );
                Ok(ExecutedJob {
                    total_energy_ha: eval0.energy_ha,
                    log_text,
                    fchk_text: eval0.fchk_text,
                    checkpoint: eval0.checkpoint,
                    json_payload: payload,
                    summary_line,
                    n_cycles: eval0.n_cycles,
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: deck.molecule.clone(),
                    gradient_au: grad_vecs,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::OptFreq {
                tight,
                symmetry_number,
            } => {
                ensure_gradient_supported(deck)?;
                let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
                let cb = RefCell::new(on_progress);
                let prev_guess: RefCell<Option<scf_core::OrbitalReuseGuess>> = RefCell::new(None);
                let scf_cycles_acc: RefCell<(usize, usize)> = RefCell::new((0, 0));
                let opt = optimize_geometry(
                    &deck.molecule,
                    &opt_cfg,
                    |mol| {
                        wait_ctrl(false)?;
                        let mut guard = cb.borrow_mut();
                        let guess_ref = prev_guess.borrow().clone();
                        let ev = evaluate_single_point_with_options(
                            mol,
                            deck,
                            backend,
                            true,
                            false,
                            cancel,
                            ctrl,
                            *guard,
                            guess_ref.as_ref(),
                        )?;
                        {
                            let mut acc = scf_cycles_acc.borrow_mut();
                            acc.0 += ev.n_cycles;
                            acc.1 += 1;
                        }
                        if ev.reuse_guess.is_some() {
                            *prev_guess.borrow_mut() = ev.reuse_guess.clone();
                        }
                        let g = ev.gradient.ok_or_else(|| {
                            EngineError::Numerical("missing analytical gradient in Opt".into())
                        })?;
                        Ok((ev.energy_ha, g))
                    },
                    |step| {
                        let _ = wait_ctrl(true);
                        let mut guard = cb.borrow_mut();
                        (*guard)(ProgressEvent::OptStep(step));
                    },
                )?;
                let final_guess = prev_guess.borrow().clone();
                let mut final_eval = evaluate_single_point_with_guess(
                    &opt.final_molecule,
                    deck,
                    backend,
                    true,
                    cancel,
                    ctrl,
                    *cb.borrow_mut(),
                    final_guess.as_ref(),
                )?;
                let ref_guess = final_eval.reuse_guess.clone();
                {
                    let mut acc = scf_cycles_acc.borrow_mut();
                    acc.0 += final_eval.n_cycles;
                    acc.1 += 1;
                }
                let fcfg = FreqConfig {
                    symmetry_number,
                    ..Default::default()
                };
                let freq =
                    compute_frequencies(&opt.final_molecule, final_eval.energy_ha, &fcfg, |mol| {
                        wait_ctrl(false)?;
                        let mut guard = cb.borrow_mut();
                        let ev = evaluate_single_point_with_options(
                            mol,
                            deck,
                            backend,
                            true,
                            false,
                            cancel,
                            ctrl,
                            *guard,
                            ref_guess.as_ref(),
                        )?;
                        {
                            let mut acc = scf_cycles_acc.borrow_mut();
                            acc.0 += ev.n_cycles;
                            acc.1 += 1;
                        }
                        let g = ev.gradient.ok_or_else(|| {
                            EngineError::Numerical("missing analytical gradient in Freq".into())
                        })?;
                        Ok((g, ev.dipole_au))
                    })?;
                let (tot_scf, n_pts) = *scf_cycles_acc.borrow();
                let mean_scf = if n_pts > 0 {
                    tot_scf as f64 / n_pts as f64
                } else {
                    0.0
                };
                if let Some(ref mut chk) = final_eval.checkpoint {
                    chk.opt_steps = opt.steps.clone();
                    chk.frequency_result = Some(freq.clone());
                }
                let mut log_text = final_eval.log_text;
                let grad_vecs = final_eval
                    .gradient
                    .as_ref()
                    .map(|g| g.gradient_ha_per_bohr.clone());
                if let Some(g) = &final_eval.gradient {
                    append_gradient_section(&mut log_text, &opt.final_molecule, g);
                    if let Some(ref mut ft) = final_eval.fchk_text {
                        append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                    }
                }
                append_opt_section(&mut log_text, &opt);
                append_freq_section(&mut log_text, &opt.final_molecule, &freq);
                log_text.push_str(&format!(
                "Orbital guess reuse ({}): {n_pts} points, {tot_scf} SCF cycles (mean {mean_scf:.2}/point)\n",
                if scf_core::guess_reuse_enabled() { "enabled" } else { "disabled" }
            ));
                if let Some(ref mut ft) = final_eval.fchk_text {
                    append_fchk_freq_section(ft, &opt.final_molecule, &freq);
                }
                let payload = json!({
                    "job": "OptFreq",
                    "opt": opt,
                    "freq": freq,
                });
                let summary_line = format!(
                    "Normal termination of OpenQC: Opt+Freq (E={:.12} Eh, ZPE={:.6} Eh)",
                    opt.final_energy_ha, freq.thermochemistry.zero_point_energy_ha
                );
                Ok(ExecutedJob {
                    total_energy_ha: opt.final_energy_ha,
                    log_text,
                    fchk_text: final_eval.fchk_text,
                    checkpoint: final_eval.checkpoint,
                    json_payload: payload,
                    summary_line,
                    n_cycles: opt.steps.len(),
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: opt.final_molecule,
                    gradient_au: grad_vecs,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::TsOpt { tight, qst2, qst3 } => {
                ensure_gradient_supported(deck)?;
                let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
                let cb = RefCell::new(on_progress);
                let mut eval_fn = |mol: &Molecule| {
                    wait_ctrl(false)?;
                    let ev = evaluate_single_point(
                        mol,
                        deck,
                        backend,
                        true,
                        cancel,
                        ctrl,
                        *cb.borrow_mut(),
                    )?;
                    let g = ev
                        .gradient
                        .ok_or_else(|| EngineError::Numerical("missing grad in Opt=TS".into()))?;
                    Ok((ev.energy_ha, g))
                };
                let (ts_init, tangent) = if qst3 && deck.secondary_molecules.len() >= 2 {
                    qst_initial_guess(
                        &deck.molecule,
                        &deck.secondary_molecules[0],
                        Some(&deck.secondary_molecules[1]),
                        7,
                        &mut eval_fn,
                    )?
                } else if qst2 && !deck.secondary_molecules.is_empty() {
                    qst_initial_guess(
                        &deck.molecule,
                        &deck.secondary_molecules[0],
                        None,
                        9,
                        &mut eval_fn,
                    )?
                } else {
                    (deck.molecule.clone(), None)
                };
                let ts = optimize_ts(&ts_init, &opt_cfg, tangent.as_deref(), eval_fn, |step| {
                    let _ = wait_ctrl(true);
                    (*cb.borrow_mut())(ProgressEvent::OptStep(step));
                })?;
                let mut final_eval = evaluate_single_point(
                    &ts.final_molecule,
                    deck,
                    backend,
                    true,
                    cancel,
                    ctrl,
                    *cb.borrow_mut(),
                )?;
                if let Some(ref mut chk) = final_eval.checkpoint {
                    chk.opt_steps = ts.steps.clone();
                }
                let mut log_text = final_eval.log_text;
                let grad_vecs = final_eval
                    .gradient
                    .as_ref()
                    .map(|g| g.gradient_ha_per_bohr.clone());
                append_ts_section(&mut log_text, &ts);
                let payload =
                    serde_json::to_value(&ts).map_err(|e| EngineError::Io(e.to_string()))?;
                let summary_line = format!(
                    "Normal termination of OpenQC: Opt=TS {} (E={:.12} Eh, n_neg={})",
                    if ts.converged { "converged" } else { "stopped" },
                    ts.final_energy_ha,
                    ts.n_negative_eigenvalues
                );
                Ok(ExecutedJob {
                    total_energy_ha: ts.final_energy_ha,
                    log_text,
                    fchk_text: final_eval.fchk_text,
                    checkpoint: final_eval.checkpoint,
                    json_payload: payload,
                    summary_line,
                    n_cycles: ts.steps.len(),
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: ts.final_molecule,
                    gradient_au: grad_vecs,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::Scan { mode } => {
                ensure_gradient_supported(deck)?;
                let opt_cfg = OptConfig::default().with_algorithm(deck.opt_algorithm);
                let cb = RefCell::new(on_progress);
                let prev_guess: RefCell<Option<scf_core::OrbitalReuseGuess>> = RefCell::new(None);
                let scf_cycles_acc: RefCell<(usize, usize)> = RefCell::new((0, 0));
                let scan = run_coordinate_scan(
                    &deck.molecule,
                    &deck.mod_redundant,
                    mode,
                    &opt_cfg,
                    |mol| {
                        wait_ctrl(false)?;
                        let guess_ref = prev_guess.borrow().clone();
                        let ev = evaluate_single_point_with_options(
                            mol,
                            deck,
                            backend,
                            true,
                            false,
                            cancel,
                            ctrl,
                            *cb.borrow_mut(),
                            guess_ref.as_ref(),
                        )?;
                        {
                            let mut acc = scf_cycles_acc.borrow_mut();
                            acc.0 += ev.n_cycles;
                            acc.1 += 1;
                        }
                        if ev.reuse_guess.is_some() {
                            *prev_guess.borrow_mut() = ev.reuse_guess.clone();
                        }
                        let g = ev
                            .gradient
                            .ok_or_else(|| EngineError::Numerical("missing grad in Scan".into()))?;
                        Ok((ev.energy_ha, g))
                    },
                )?;
                let last_mol = scan
                    .points
                    .last()
                    .map(|p| molecule_with_coords_slice(&deck.molecule, &p.coords_bohr))
                    .transpose()?
                    .unwrap_or_else(|| deck.molecule.clone());
                let final_guess = prev_guess.borrow().clone();
                let mut final_eval = evaluate_single_point_with_guess(
                    &last_mol,
                    deck,
                    backend,
                    false,
                    cancel,
                    ctrl,
                    *cb.borrow_mut(),
                    final_guess.as_ref(),
                )?;
                let (tot_scf, n_pts) = *scf_cycles_acc.borrow();
                let mean_scf = if n_pts > 0 {
                    tot_scf as f64 / n_pts as f64
                } else {
                    0.0
                };
                let mut log_text = final_eval.log_text;
                append_scan_section(&mut log_text, &scan);
                log_text.push_str(&format!(
                "Orbital guess reuse ({}): {n_pts} points, {tot_scf} SCF cycles (mean {mean_scf:.2}/point)\n",
                if scf_core::guess_reuse_enabled() { "enabled" } else { "disabled" }
            ));
                final_eval.json_payload["scan"] =
                    serde_json::to_value(&scan).map_err(|e| EngineError::Io(e.to_string()))?;
                final_eval.json_payload["mean_scf_cycles_per_point"] = json!(mean_scf);
                let summary_line = format!(
                    "Normal termination of OpenQC: Scan ({} points)",
                    scan.points.len()
                );
                Ok(ExecutedJob {
                    total_energy_ha: scan
                        .points
                        .last()
                        .map_or(final_eval.energy_ha, |p| p.energy_ha),
                    log_text,
                    fchk_text: final_eval.fchk_text,
                    checkpoint: final_eval.checkpoint,
                    json_payload: final_eval.json_payload,
                    summary_line,
                    n_cycles: scan.points.len(),
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: last_mol,
                    gradient_au: None,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
            JobKind::Irc {
                direction,
                max_points,
                step_size_mbohr,
            } => {
                ensure_gradient_supported(deck)?;
                let step_bohr = (step_size_mbohr as f64) * 1.0e-3;
                let cb = RefCell::new(on_progress);
                let prev_guess: RefCell<Option<scf_core::OrbitalReuseGuess>> = RefCell::new(None);
                let scf_cycles_acc: RefCell<(usize, usize)> = RefCell::new((0, 0));
                let irc = run_irc(&deck.molecule, direction, max_points, step_bohr, |mol| {
                    wait_ctrl(false)?;
                    let guess_ref = prev_guess.borrow().clone();
                    let ev = evaluate_single_point_with_options(
                        mol,
                        deck,
                        backend,
                        true,
                        false,
                        cancel,
                        ctrl,
                        *cb.borrow_mut(),
                        guess_ref.as_ref(),
                    )?;
                    {
                        let mut acc = scf_cycles_acc.borrow_mut();
                        acc.0 += ev.n_cycles;
                        acc.1 += 1;
                    }
                    if ev.reuse_guess.is_some() {
                        *prev_guess.borrow_mut() = ev.reuse_guess.clone();
                    }
                    let g = ev
                        .gradient
                        .ok_or_else(|| EngineError::Numerical("missing grad in IRC".into()))?;
                    Ok((ev.energy_ha, g))
                })?;
                let last_mol = irc
                    .points
                    .last()
                    .map(|p| molecule_with_coords_slice(&deck.molecule, &p.coords_bohr))
                    .transpose()?
                    .unwrap_or_else(|| deck.molecule.clone());
                let final_guess = prev_guess.borrow().clone();
                let mut final_eval = evaluate_single_point_with_guess(
                    &last_mol,
                    deck,
                    backend,
                    false,
                    cancel,
                    ctrl,
                    *cb.borrow_mut(),
                    final_guess.as_ref(),
                )?;
                let (tot_scf, n_pts) = *scf_cycles_acc.borrow();
                let mean_scf = if n_pts > 0 {
                    tot_scf as f64 / n_pts as f64
                } else {
                    0.0
                };
                let mut log_text = final_eval.log_text;
                append_irc_section(&mut log_text, &irc);
                log_text.push_str(&format!(
                "Orbital guess reuse ({}): {n_pts} points, {tot_scf} SCF cycles (mean {mean_scf:.2}/point)\n",
                if scf_core::guess_reuse_enabled() { "enabled" } else { "disabled" }
            ));
                final_eval.json_payload["irc"] =
                    serde_json::to_value(&irc).map_err(|e| EngineError::Io(e.to_string()))?;
                final_eval.json_payload["mean_scf_cycles_per_point"] = json!(mean_scf);
                let summary_line = format!(
                    "Normal termination of OpenQC: IRC ({} points, E_TS={:.6} Eh)",
                    irc.points.len(),
                    irc.ts_energy_ha
                );
                Ok(ExecutedJob {
                    total_energy_ha: irc.ts_energy_ha,
                    log_text,
                    fchk_text: final_eval.fchk_text,
                    checkpoint: final_eval.checkpoint,
                    json_payload: final_eval.json_payload,
                    summary_line,
                    n_cycles: irc.points.len(),
                    gpu_telemetry: backend.gpu_telemetry(),
                    final_molecule: last_mol,
                    gradient_au: None,
                    telemetry_lines: Vec::new(),
                    telemetry_json: None,
                    streamed_to_log: false,
                })
            }
        }
    }?;
    let fchk_job_type = match deck.job_kind {
        JobKind::SinglePoint => "SP",
        JobKind::Force => "Force",
        JobKind::Opt { .. } => "FOpt",
        JobKind::Freq { .. } | JobKind::OptFreq { .. } => "Freq",
        JobKind::TsOpt { .. } => "TS",
        JobKind::Scan { .. } => "Scan",
        JobKind::Irc { .. } => "IRC",
    };
    if let Some(ref mut ft) = executed.fchk_text {
        set_fchk_job_type(ft, fchk_job_type);
    }
    if matches!(
        deck.job_kind,
        JobKind::Opt { .. }
            | JobKind::OptFreq { .. }
            | JobKind::TsOpt { .. }
            | JobKind::Scan { .. }
            | JobKind::Irc { .. }
    ) {
        rewrite_orientations(
            &mut executed.log_text,
            &deck.molecule,
            &executed.final_molecule,
        );
    }
    let sym_mode = deck
        .symmetry_mode
        .as_deref()
        .and_then(molecule_model::SymmetryMode::from_keyword)
        .unwrap_or(molecule_model::SymmetryMode::Standard);
    let mut sym_report = if deck.symm_symmetrize {
        let (_, r) = molecule_model::symmetrize_molecule(&executed.final_molecule, sym_mode);
        r
    } else if deck.symm_reorient {
        let (_, r) = molecule_model::reorient_molecule(&executed.final_molecule, sym_mode);
        r
    } else {
        molecule_model::analyze_symmetry(&executed.final_molecule, sym_mode)
    };
    if sym_mode == molecule_model::SymmetryMode::Off {
        sym_report.mode = "off".to_string();
    }
    let irrep_hint = molecule_model::default_irrep_label_for_group(&sym_report.point_group);
    executed.log_text.push_str(&format!(
        "\nPoint group: {} (mode={}, tol={:.1e} A, linear={}, inversion={}, sigma={}, principal_irrep={})\n",
        sym_report.point_group,
        sym_report.mode,
        sym_report.tolerance_ang,
        sym_report.is_linear,
        sym_report.has_inversion,
        sym_report.symmetry_number,
        irrep_hint,
    ));
    if executed.json_payload.is_object() {
        let mut sym_json =
            serde_json::to_value(&sym_report).map_err(|e| EngineError::Io(e.to_string()))?;
        sym_json["principal_irrep"] = json!(irrep_hint);
        executed.json_payload["symmetry"] = sym_json;
    }
    Ok(executed)
}

pub fn write_executed_artifacts(
    log_path: &Path,
    fchk_path: Option<&Path>,
    ochk_path: Option<&Path>,
    job: &ExecutedJob,
) -> Result<()> {
    let schema = qcschema::resolve_results_schema(None).unwrap_or(2);
    write_executed_artifacts_with_schema(log_path, fchk_path, ochk_path, job, schema)
}

pub fn write_executed_artifacts_with_schema(
    log_path: &Path,
    fchk_path: Option<&Path>,
    ochk_path: Option<&Path>,
    job: &ExecutedJob,
    schema_version: u32,
) -> Result<()> {
    if !job.streamed_to_log {
        write_file_atomic(log_path, job.log_text.as_bytes())?;
    }
    if let (Some(fp), Some(ft)) = (fchk_path, &job.fchk_text) {
        write_file_atomic(fp, ft.as_bytes())?;
    }
    if let (Some(op), Some(chk)) = (ochk_path, &job.checkpoint)
        && let Ok(bytes) = serde_json::to_vec_pretty(chk)
    {
        write_file_atomic(op, &bytes)?;
    }
    if let Some(tjson) = &job.telemetry_json {
        let tpath = log_path.with_extension("telemetry.json");
        if let Ok(bytes) = serde_json::to_vec_pretty(tjson) {
            let _ = write_file_atomic(&tpath, &bytes);
        }
    }
    let mut results_doc = qcschema::build_results_document(job, schema_version);
    results_doc["telemetry"] = serde_json::json!(job.telemetry_json);
    let rpath = log_path.with_extension("results.json");
    if let Ok(bytes) = serde_json::to_vec_pretty(&results_doc) {
        let _ = write_file_atomic(&rpath, &bytes);
    }
    Ok(())
}

struct SinglePointEval {
    energy_ha: f64,
    dipole_au: [f64; 3],
    gradient: Option<NuclearGradient>,
    log_text: String,
    fchk_text: Option<String>,
    checkpoint: Option<NativeCheckpoint>,
    json_payload: Value,
    summary_label: String,
    n_cycles: usize,
    reuse_guess: Option<scf_core::OrbitalReuseGuess>,
}

fn ensure_scrf_supported(deck: &ParsedJobDeck) -> Result<()> {
    let Some(ref pcm) = deck.pcm else {
        return Ok(());
    };
    let model = match pcm.kind {
        PcmKind::Cpcm => "C-PCM",
        PcmKind::IefPcm => "IEF-PCM",
        PcmKind::Cosmo => "COSMO",
        PcmKind::Smd => "SMD (experimental)",
    };
    if pcm.kind == PcmKind::Smd && SmdSolventDescriptors::from_name(&pcm.solvent_name).is_none() {
        return Err(EngineError::UnsupportedFeature(format!(
            "SCRF=SMD solvent '{}' is not in the SMD descriptor table (supported: water, methanol, ethanol, acetonitrile, dmso, thf, acetone, dichloromethane, chloroform, toluene, benzene, cyclohexane, n-hexane, dmf)",
            pcm.solvent_name
        )));
    }
    match deck.method {
        CalculationMethod::Rhf
        | CalculationMethod::Uhf
        | CalculationMethod::Rohf
        | CalculationMethod::Dft { .. } => Ok(()),
        CalculationMethod::Mp2 => Err(EngineError::UnsupportedFeature(format!(
            "SCRF ({model}) with MP2 is not supported yet (post-SCF solvent response not implemented)"
        ))),
        CalculationMethod::Ump2 => Err(EngineError::UnsupportedFeature(format!(
            "SCRF ({model}) with UMP2 is not supported yet (post-SCF solvent response not implemented)"
        ))),
        CalculationMethod::Ccsd { triples, .. } => {
            let name = if triples { "CCSD(T)" } else { "CCSD" };
            Err(EngineError::UnsupportedFeature(format!(
                "SCRF ({model}) with {name} is not supported yet (post-SCF solvent response not implemented)"
            )))
        }
        CalculationMethod::Casscf { .. } => Err(EngineError::UnsupportedFeature(format!(
            "SCRF ({model}) with CASSCF is not supported yet (post-SCF solvent response not implemented)"
        ))),
        CalculationMethod::Cis { .. } => Err(EngineError::UnsupportedFeature(format!(
            "SCRF ({model}) with CIS is not supported yet (excited-state solvent response not implemented)"
        ))),
        CalculationMethod::Tddft { .. } => Err(EngineError::UnsupportedFeature(format!(
            "SCRF ({model}) with TD-DFT is not supported yet (excited-state solvent response not implemented)"
        ))),
    }
}

/// Export PCM cavity radii, dielectric, Lebedev order, and tessera count as JSON.
pub fn export_cavity_json(deck: &ParsedJobDeck) -> Result<String> {
    let pcm = deck.pcm.as_ref().ok_or_else(|| {
        EngineError::UnsupportedFeature("--export-cavity requires an SCRF keyword".into())
    })?;
    let basis = load_deck_basis(deck, &deck.molecule)?;
    let mol_eff = molecule_with_ecps(&basis, &deck.molecule)?;
    let solver = PcmSolver::build(&mol_eff, &basis, pcm.clone())?;
    let atoms: Vec<Value> = mol_eff
        .atoms
        .iter()
        .zip(solver.atom_radii_bohr.iter())
        .enumerate()
        .map(|(i, (a, &r))| {
            json!({
                "index": i,
                "symbol": a.element.symbol,
                "atomic_number": a.element.atomic_number,
                "radius_bohr": r,
            })
        })
        .collect();
    let payload = json!({
        "kind": format!("{:?}", solver.config.kind),
        "solvent": solver.config.solvent_name,
        "epsilon": solver.config.dielectric_eps,
        "vdw_scale": solver.config.vdw_scale,
        "lebedev_points": solver.config.lebedev_points,
        "n_tesserae": solver.n_tesserae,
        "surface_area_bohr2": solver.surface_area_bohr2,
        "atoms": atoms,
    });
    serde_json::to_string_pretty(&payload).map_err(|e| EngineError::Io(e.to_string()))
}

fn solvation_grad_step_bohr() -> Result<f64> {
    match std::env::var("OPENQC_SOLV_GRAD_STEP") {
        Ok(s) if !s.trim().is_empty() => {
            let v = s.trim().parse::<f64>().map_err(|_| {
                EngineError::UnsupportedFeature(format!(
                    "invalid OPENQC_SOLV_GRAD_STEP='{s}' (expected positive float in Bohr)"
                ))
            })?;
            if !v.is_finite() || v <= 0.0 {
                return Err(EngineError::UnsupportedFeature(format!(
                    "OPENQC_SOLV_GRAD_STEP must be finite and > 0.0 Bohr, got {v}"
                )));
            }
            Ok(v)
        }
        _ => Ok(0.005_f64),
    }
}

#[allow(clippy::too_many_arguments)]
fn numerical_solvation_gradient(
    molecule: &Molecule,
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    cancel: Option<&AtomicBool>,
    ctrl: Option<&ExecutionControl>,
    reuse_guess: Option<&scf_core::OrbitalReuseGuess>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<NuclearGradient> {
    let h = solvation_grad_step_bohr()?;
    let n_atoms = molecule.atoms.len();
    let total_evals = 2 * 3 * n_atoms;
    let msg = format!(
        "numerical solvation gradient (2x3N SCF evaluations): {total_evals} evaluations, step={h:.4} Bohr"
    );
    on_progress(ProgressEvent::Stage(&msg));
    let mut grad = vec![[0.0_f64; 3]; n_atoms];
    for a in 0..n_atoms {
        for q in 0..3 {
            let mut ap = molecule.atoms.clone();
            let mut am = molecule.atoms.clone();
            let mut pp = ap[a].position_bohr.0;
            let mut pm = am[a].position_bohr.0;
            pp[q] += h;
            pm[q] -= h;
            ap[a] = molecule_model::Atom {
                position_bohr: quantum_types::Bohr3(pp),
                ..ap[a].clone()
            };
            am[a] = molecule_model::Atom {
                position_bohr: quantum_types::Bohr3(pm),
                ..am[a].clone()
            };
            let mp = Molecule::new(
                molecule.name.clone(),
                ap,
                molecule.charge,
                molecule.multiplicity,
            )?;
            let mm = Molecule::new(
                molecule.name.clone(),
                am,
                molecule.charge,
                molecule.multiplicity,
            )?;
            let ep = evaluate_single_point_with_options(
                &mp,
                deck,
                backend,
                false,
                false,
                cancel,
                ctrl,
                on_progress,
                reuse_guess,
            )?
            .energy_ha;
            let em = evaluate_single_point_with_options(
                &mm,
                deck,
                backend,
                false,
                false,
                cancel,
                ctrl,
                on_progress,
                reuse_guess,
            )?
            .energy_ha;
            grad[a][q] = (ep - em) / (2.0 * h);
        }
    }
    Ok(NuclearGradient::from_atom_grads(grad))
}

fn ensure_gradient_supported(deck: &ParsedJobDeck) -> Result<()> {
    if let Some(ref pcm) = deck.pcm
        && pcm.kind == PcmKind::Smd
    {
        return Err(EngineError::UnsupportedFeature(
            "analytical SMD (experimental) solvation nuclear gradients are not supported yet (missing electrostatic PCM nuclear derivative); use SinglePoint".into(),
        ));
    }
    match deck.method {
        CalculationMethod::Ump2 => Err(EngineError::UnsupportedFeature(
            "analytical UMP2 nuclear gradients are not supported yet; use closed-shell RMP2 or UHF/DFT".into(),
        )),
        CalculationMethod::Ccsd { .. } | CalculationMethod::Casscf { .. } => {
            Err(EngineError::UnsupportedFeature(
                "analytical CCSD/CASSCF nuclear gradients are not supported yet; use SinglePoint or MP2/DFT/HF gradients".into(),
            ))
        }
        CalculationMethod::Cis { .. } | CalculationMethod::Tddft { .. } => {
            Err(EngineError::UnsupportedFeature(
                "analytical excited-state (CIS/TD-DFT) nuclear gradients are not supported yet"
                    .into(),
            ))
        }
        _ => Ok(()),
    }
}

fn load_deck_basis(deck: &ParsedJobDeck, molecule: &Molecule) -> Result<BasisSet> {
    let low = deck.basis_name.trim().to_ascii_lowercase();
    if low == "gen" || low == "genecp" || low == "gen_ecp" {
        let block =
            deck.custom_basis_section
                .as_deref()
                .ok_or_else(|| EngineError::InvalidBasisSet {
                    basis: deck.basis_name.clone(),
                    reason: "Gen/GenECP requires custom basis/ECP section after coordinates".into(),
                })?;
        parse_gen_basis_and_ecp(block, molecule, deck.basis_convention, low != "gen")
    } else {
        load_builtin_basis(&deck.basis_name, molecule, deck.basis_convention)
    }
}

fn molecule_with_ecps(basis: &BasisSet, molecule: &Molecule) -> Result<Molecule> {
    let mut mol_eff = molecule.clone();
    basis.apply_ecps_to_molecule(&mut mol_eff)?;
    Ok(mol_eff)
}

fn dft_total_density(dft: &dft_core::DftResult) -> Vec<f64> {
    if let Some(ref beta) = dft.beta_density_matrix {
        dft.alpha_density_matrix
            .iter()
            .zip(beta)
            .map(|(a, b)| a + b)
            .collect()
    } else {
        dft.alpha_density_matrix.clone()
    }
}

fn dft_to_rhf_shim(dft: &dft_core::DftResult) -> RhfResult {
    RhfResult {
        spin_kind: dft.spin_kind,
        n_electrons: dft.n_electrons,
        n_occ: dft.n_alpha,
        n_basis: dft.n_basis,
        n_independent: dft.n_independent,
        nuclear_repulsion_ha: dft.nuclear_repulsion_ha,
        electronic_energy_ha: dft.total_energy_ha - dft.nuclear_repulsion_ha,
        total_energy_ha: dft.total_energy_ha,
        kinetic_energy_ha: 0.0,
        virial_ratio: 0.0,
        converged: dft.converged,
        cycles: dft.cycles.clone(),
        orbital_energies_ha: dft.alpha_orbital_energies_ha.clone(),
        mo_coefficients: dft.alpha_mo_coefficients.clone(),
        density_matrix: dft_total_density(dft),
        mulliken_charges: dft.mulliken_charges.clone(),
        dipole_au: dft.dipole_au,
        dipole_debye: dft.dipole_debye,
    }
}

fn molecule_with_coords_slice(template: &Molecule, coords: &[[f64; 3]]) -> Result<Molecule> {
    let atoms = template
        .atoms
        .iter()
        .zip(coords)
        .map(|(a, &pos)| molecule_model::Atom {
            element: a.element,
            nuclear_charge: a.nuclear_charge,
            position_bohr: quantum_types::Bohr3(pos),
            mass_amu: a.mass_amu,
            frozen: a.frozen,
        })
        .collect();
    Molecule::new(
        template.name.clone(),
        atoms,
        template.charge,
        template.multiplicity,
    )
}

fn eval_static_polarizability_for_deck(
    molecule: &Molecule,
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    cancel: Option<&AtomicBool>,
    ctrl: Option<&ExecutionControl>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<[f64; 9]> {
    let basis = load_deck_basis(deck, molecule)?;
    let mol_eff = molecule_with_ecps(&basis, molecule)?;
    let rhf = match deck.method {
        CalculationMethod::Dft {
            functional,
            unrestricted: false,
        } => {
            let dft_cfg = DftConfig {
                functional,
                custom_xc: None,
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                eri_cache_budget_bytes: deck.scf_config.eri_cache_budget_bytes.or_else(|| {
                    Some(
                        RuntimeResourceBudget::from_deck_and_backend(deck, backend)
                            .effective_ram_bytes
                            / 2,
                    )
                }),
                reuse_guess: None,
                ao_cache_budget_bytes: Some(
                    RuntimeResourceBudget::from_deck_and_backend(deck, backend).effective_ram_bytes
                        / 4,
                ),
                ao_screen_threshold: None,
                grid_ramp: false,
            };
            let dft = run_rks_with_ext(&mol_eff, &basis, backend, &dft_cfg, None, cancel, |c| {
                on_progress(ProgressEvent::ScfCycle(c))
            })?;
            dft_to_rhf_shim(&dft)
        }
        _ => run_rhf_with_ext(
            &mol_eff,
            &basis,
            backend,
            &deck.scf_config,
            None,
            cancel,
            |c| {
                if let Some(ctr) = ctrl {
                    let _ = ctr.wait_if_paused(false);
                }
                on_progress(ProgressEvent::ScfCycle(c))
            },
        )?,
    };
    let pol = compute_static_polarizability(&mol_eff, &basis, &rhf)?;
    Ok(pol.tensor_au)
}

#[allow(clippy::too_many_arguments)]
fn apply_post_scf_properties(
    mol_eff: &Molecule,
    basis: &BasisSet,
    deck: &ParsedJobDeck,
    density_tot: &[f64],
    alpha_beta_density: Option<(&[f64], &[f64])>,
    rhf_for_nmr: Option<&RhfResult>,
    dft_for_nmr: Option<&DftResult>,
    need_grad: bool,
    gradient: &mut Option<NuclearGradient>,
    energy_ha: &mut f64,
    log_text: &mut String,
    json_payload: &mut Value,
) -> Result<()> {
    if let Some(ref pcm) = deck.pcm
        && pcm.kind == PcmKind::Smd
    {
        let desc = SmdSolventDescriptors::from_name(&pcm.solvent_name).ok_or_else(|| {
            EngineError::UnsupportedFeature(format!(
                "SCRF=SMD solvent '{}' is not in the SMD descriptor table",
                pcm.solvent_name
            ))
        })?;
        let smd = evaluate_smd_cds(mol_eff, &desc);
        *energy_ha += smd.cds_energy_ha;
        append_smd_section(log_text, &pcm.solvent_name, &smd);
        json_payload["smd_cds"] =
            serde_json::to_value(&smd).map_err(|e| EngineError::Io(e.to_string()))?;
        if need_grad {
            let cds_g = smd_cds_gradient(mol_eff, &desc);
            if let Some(ref mut g) = *gradient {
                let mut comb = g.gradient_ha_per_bohr.clone();
                for (a, ga) in comb.iter_mut().enumerate() {
                    ga[0] += cds_g[a][0];
                    ga[1] += cds_g[a][1];
                    ga[2] += cds_g[a][2];
                }
                *g = NuclearGradient::from_atom_grads(comb);
            }
        }
    }

    if deck.nbo {
        let nb = basis.n_basis();
        let one_e = compute_one_electron_integrals(mol_eff, basis)?;
        let p_tot = Matrix64::from_row_major(nb, nb, density_tot)?;
        let pa_pb = match alpha_beta_density {
            Some((a, b)) => Some((
                Matrix64::from_row_major(nb, nb, a)?,
                Matrix64::from_row_major(nb, nb, b)?,
            )),
            None => None,
        };
        let nbo = compute_nbo_analysis(
            mol_eff,
            basis,
            &one_e.overlap,
            &p_tot,
            pa_pb.as_ref().map(|(a, b)| (a, b)),
        )?;
        append_nbo_section(log_text, &nbo);
        json_payload["nbo"] =
            serde_json::to_value(&nbo).map_err(|e| EngineError::Io(e.to_string()))?;
    }

    if let Some(esp_k) = deck.esp_charges {
        let kind = match esp_k {
            EspChargeKind::ChelpG => EspGridKind::ChelpG,
            EspChargeKind::MerzKollman => EspGridKind::MerzKollman,
        };
        let esp = compute_esp_charges(mol_eff, basis, density_tot, kind)?;
        append_esp_charges_section(log_text, mol_eff, &esp);
        json_payload["esp_charges"] =
            serde_json::to_value(&esp).map_err(|e| EngineError::Io(e.to_string()))?;
    }

    if deck.nmr {
        if deck.pcm.is_some() {
            log_text.push_str(
                "\nNote: SCRF + NMR (experimental): using solvated SCF orbitals and Fock matrix \
(a static first-order magnetic perturbation induces zero first-order real reaction-field response).\n",
            );
        }
        match deck.method {
            CalculationMethod::Rhf => {
                if let Some(rhf) = rhf_for_nmr {
                    let _post_scf_guard = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::PostScf,
                    );
                    let mut nmr = compute_nmr_shielding(mol_eff, basis, rhf)?;
                    if deck.nmr_reference.as_deref() == Some("TMS") {
                        let ref_by_sym = cached_tms_shieldings_for_deck(deck)?;
                        scf_core::apply_reference_shifts(&mut nmr, "TMS", &ref_by_sym);
                    }
                    append_nmr_section(log_text, &nmr);
                    append_nmr_shifts_section(log_text, &nmr);
                    json_payload["nmr"] =
                        serde_json::to_value(&nmr).map_err(|e| EngineError::Io(e.to_string()))?;
                } else {
                    return Err(EngineError::UnsupportedFeature(
                        "NMR shielding requires a closed-shell RHF reference wavefunction".into(),
                    ));
                }
            }
            CalculationMethod::Dft {
                unrestricted: false,
                functional,
            } => {
                if let Some(dft) = dft_for_nmr {
                    let _post_scf_guard = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::PostScf,
                    );
                    let mut num = 0.0_f64;
                    let mut den = 0.0_f64;
                    let mut cx = 0.0_f64;
                    let mut cy = 0.0_f64;
                    let mut cz = 0.0_f64;
                    for a in &mol_eff.atoms {
                        let z = a.nuclear_charge;
                        cx += z * a.position_bohr.0[0];
                        cy += z * a.position_bohr.0[1];
                        cz += z * a.position_bohr.0[2];
                        num += 1.0;
                        den += z;
                    }
                    let gauge_origin = if den > 1.0e-12 && num > 0.0 {
                        [cx / den, cy / den, cz / den]
                    } else {
                        [0.0, 0.0, 0.0]
                    };
                    let mut nmr = compute_rks_nmr_shielding_giao(
                        mol_eff,
                        basis,
                        dft,
                        deck.dft_grid,
                        gauge_origin,
                        DEFAULT_CPHF_MAG_TOL,
                    )?;
                    if deck.nmr_reference.as_deref() == Some("TMS") {
                        let ref_by_sym = cached_tms_shieldings_for_deck(deck)?;
                        scf_core::apply_reference_shifts(&mut nmr, "TMS", &ref_by_sym);
                    }
                    append_nmr_section(log_text, &nmr);
                    append_nmr_shifts_section(log_text, &nmr);
                    json_payload["nmr"] =
                        serde_json::to_value(&nmr).map_err(|e| EngineError::Io(e.to_string()))?;
                } else {
                    return Err(EngineError::UnsupportedFeature(format!(
                        "DFT GIAO NMR requires a closed-shell RKS reference wavefunction ({})",
                        functional.name()
                    )));
                }
            }
            _ => {
                return Err(EngineError::UnsupportedFeature(
                    "NMR shielding is only supported for closed-shell RHF and RKS (LDA/GGA/global hybrid) in this release".into(),
                ));
            }
        }
    }

    Ok(())
}

fn cached_tms_shieldings_for_deck(deck: &ParsedJobDeck) -> Result<Vec<(String, f64)>> {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    type TmsShieldingCache = OnceLock<Mutex<HashMap<String, Vec<(String, f64)>>>>;
    static CACHE: TmsShieldingCache = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    let key = format!(
        "{:?}|{}|{:?}|{:?}",
        deck.method, deck.basis_name, deck.basis_convention, deck.dft_grid
    );
    if let Ok(guard) = cache.lock()
        && let Some(hit) = guard.get(&key)
    {
        return Ok(hit.clone());
    }
    let tms_mol = scf_core::tms_reference_molecule()?;
    let tms_basis = load_deck_basis(deck, &tms_mol)?;
    let backend = compute_backend::CpuReferenceBackend::detect();
    let tms_nmr = match deck.method {
        CalculationMethod::Rhf => {
            let rhf = scf_core::run_rhf(
                &tms_mol,
                &tms_basis,
                &backend,
                &deck.scf_config,
                None,
                |_| {},
            )?;
            compute_nmr_shielding(&tms_mol, &tms_basis, &rhf)?
        }
        CalculationMethod::Dft {
            unrestricted: false,
            functional,
        } => {
            let cfg = DftConfig {
                functional,
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                ..DftConfig::default()
            };
            let dft = dft_core::run_rks(&tms_mol, &tms_basis, &backend, &cfg, None, |_| {})?;
            compute_rks_nmr_shielding_giao(
                &tms_mol,
                &tms_basis,
                &dft,
                deck.dft_grid,
                [0.0, 0.0, 0.0],
                DEFAULT_CPHF_MAG_TOL,
            )?
        }
        _ => {
            return Err(EngineError::UnsupportedFeature(
                "TMS NMR referencing is only supported for closed-shell RHF and RKS".into(),
            ));
        }
    };
    let by_sym = scf_core::reference_shieldings_by_symbol(&tms_nmr);
    if let Ok(mut guard) = cache.lock() {
        guard.insert(key, by_sym.clone());
    }
    Ok(by_sym)
}

fn append_nmr_shifts_section(log_text: &mut String, nmr: &scf_core::NmrResult) {
    let Some(ref rname) = nmr.reference else {
        return;
    };
    if nmr.shifts_ppm.is_empty() {
        return;
    }
    log_text.push_str(&format!(
        "\nNMR Chemical Shifts relative to {rname} (delta = sigma_{rname} - sigma_iso, ppm):\n"
    ));
    for (atom, maybe_d) in nmr.atom_shieldings.iter().zip(nmr.shifts_ppm.iter()) {
        match maybe_d {
            Some(d) => log_text.push_str(&format!(
                "  {:>3} {:<2}  sigma_iso = {:10.4} ppm | delta = {:10.4} ppm\n",
                atom.atom_index + 1,
                atom.symbol,
                atom.isotropic_ppm,
                d
            )),
            None => log_text.push_str(&format!(
                "  {:>3} {:<2}  sigma_iso = {:10.4} ppm | delta = n/a (no {rname} atom)\n",
                atom.atom_index + 1,
                atom.symbol,
                atom.isotropic_ppm
            )),
        }
    }
}

fn deck_with_molecule(deck: &ParsedJobDeck, molecule: &Molecule) -> ParsedJobDeck {
    let mut cloned = deck.clone();
    cloned.molecule = molecule.clone();
    cloned
}

fn build_pcm_solver(
    molecule: &Molecule,
    basis: &BasisSet,
    deck: &ParsedJobDeck,
) -> Result<Option<PcmSolver>> {
    match &deck.pcm {
        Some(cfg) => Ok(Some(PcmSolver::build(molecule, basis, cfg.clone())?)),
        None => Ok(None),
    }
}

fn evaluate_single_point(
    molecule: &Molecule,
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    need_grad: bool,
    cancel: Option<&AtomicBool>,
    ctrl: Option<&ExecutionControl>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<SinglePointEval> {
    evaluate_single_point_with_options(
        molecule,
        deck,
        backend,
        need_grad,
        true,
        cancel,
        ctrl,
        on_progress,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn evaluate_single_point_with_guess(
    molecule: &Molecule,
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    need_grad: bool,
    cancel: Option<&AtomicBool>,
    ctrl: Option<&ExecutionControl>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
    reuse_guess: Option<&scf_core::OrbitalReuseGuess>,
) -> Result<SinglePointEval> {
    evaluate_single_point_with_options(
        molecule,
        deck,
        backend,
        need_grad,
        true,
        cancel,
        ctrl,
        on_progress,
        reuse_guess,
    )
}

#[allow(clippy::too_many_arguments)]
fn evaluate_single_point_with_options(
    molecule: &Molecule,
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    need_grad: bool,
    need_outputs: bool,
    cancel: Option<&AtomicBool>,
    ctrl: Option<&ExecutionControl>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
    reuse_guess: Option<&scf_core::OrbitalReuseGuess>,
) -> Result<SinglePointEval> {
    if let Some(c) = ctrl {
        c.wait_if_paused(false)?;
    }
    let d3_backend = if deck.empirical_dispersion_d3bj {
        Some(dispersion::SDftd3Backend::try_load()?)
    } else {
        None
    };
    let d4_variant = match deck.dispersion_scheme.as_deref() {
        Some("d4") => Some(dispersion::D4Variant::D4Atm),
        Some("d4-2b") => Some(dispersion::D4Variant::D4TwoBody),
        Some("d4s") => Some(dispersion::D4Variant::D4s),
        _ => None,
    };
    let d4_backend = if d4_variant.is_some() {
        Some(dispersion::Dftd4Backend::try_load()?)
    } else {
        None
    };
    if let Some(ref lx_spec) = deck.libxc_spec {
        if need_grad || !matches!(deck.job_kind, JobKind::SinglePoint) {
            return Err(EngineError::UnsupportedFeature(format!(
                "libxc functional '{lx_spec}' currently supports single-point energies only (analytic XC gradients for libxc are not implemented yet)"
            )));
        }
        if deck.nmr {
            return Err(EngineError::UnsupportedFeature(format!(
                "DFT GIAO NMR is not yet supported for libxc functional '{lx_spec}'"
            )));
        }
    }
    if deck.nmr {
        match deck.method {
            CalculationMethod::Rhf => {}
            CalculationMethod::Dft {
                unrestricted: false,
                functional,
            } if !functional.is_meta_gga() && functional.rsh_params().is_none() => {}
            CalculationMethod::Dft {
                unrestricted: false,
                functional,
            } => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "DFT GIAO NMR is not yet supported for {} (meta-GGA / range-separated hybrid)",
                    functional.name()
                )));
            }
            _ => {
                return Err(EngineError::UnsupportedFeature(
                    "NMR shielding is currently implemented only for closed-shell RHF and RKS (LDA/GGA/global hybrid) GIAO (UHF/ROHF/UKS NMR: Stage 3)".into(),
                ));
            }
        }
    }
    ensure_scrf_supported(deck)?;
    if let Some(df_mode) = deck.df_mode {
        if need_grad || !matches!(deck.job_kind, JobKind::SinglePoint) {
            return Err(EngineError::UnsupportedFeature(
                "density-fitting nuclear gradients/optimizations/frequencies are not implemented yet"
                    .into(),
            ));
        }
        if deck.nmr {
            return Err(EngineError::UnsupportedFeature(
                "density-fitting NMR response is not implemented yet".into(),
            ));
        }
        match (df_mode, deck.method) {
            (
                DensityFittingMode::RiJ,
                CalculationMethod::Dft {
                    unrestricted: false,
                    functional,
                },
            ) if functional.hf_exchange_fraction().abs() <= 1.0e-15
                && functional.rsh_params().is_none() => {}
            (
                DensityFittingMode::RiJ,
                CalculationMethod::Dft {
                    unrestricted: false,
                    functional,
                },
            ) => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "RI-J applies only to pure DFT functionals; use RI-JK for {}",
                    functional.name()
                )));
            }
            (DensityFittingMode::RiJ, _) => {
                return Err(EngineError::UnsupportedFeature(
                    "RI-J is supported only for closed-shell pure RKS DFT; use RI-JK for RHF/hybrids"
                        .into(),
                ));
            }
            (DensityFittingMode::RiJk, CalculationMethod::Rhf) => {}
            (
                DensityFittingMode::RiJk,
                CalculationMethod::Dft {
                    unrestricted: false,
                    functional,
                },
            ) if functional.rsh_params().is_none() => {}
            (DensityFittingMode::RiMp2, CalculationMethod::Mp2) => {}
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "density fitting ({df_mode:?}) is currently implemented only for closed-shell RHF, RKS (non-RSH), and RMP2 single points"
                )));
            }
        }
    }
    if need_grad {
        ensure_gradient_supported(deck)?;
    }
    // For C-PCM / IEF-PCM / COSMO, analytic gradients are not implemented yet;
    // compute the unperturbed solvated SCF + outputs and obtain forces via central differences.
    if need_grad
        && let Some(ref pcm) = deck.pcm
        && matches!(pcm.kind, PcmKind::Cpcm | PcmKind::IefPcm | PcmKind::Cosmo)
    {
        let mut base = evaluate_single_point_with_options(
            molecule,
            deck,
            backend,
            false,
            need_outputs,
            cancel,
            ctrl,
            on_progress,
            reuse_guess,
        )?;
        let t_start = std::time::Instant::now();
        let n_atoms = molecule.atoms.len();
        let num_grad = numerical_solvation_gradient(
            molecule,
            deck,
            backend,
            cancel,
            ctrl,
            base.reuse_guess.as_ref(),
            on_progress,
        )?;
        let elapsed = t_start.elapsed().as_secs_f64();
        if need_outputs {
            let step = solvation_grad_step_bohr().unwrap_or(0.005);
            let header = format!(
                "\n Note: numerical solvation gradient (2x3N SCF evaluations, {} evals, step={step:.4} Bohr, {:.3} s)\n",
                2 * 3 * n_atoms,
                elapsed
            );
            base.log_text.push_str(&header);
            append_gradient_section(&mut base.log_text, molecule, &num_grad);
            base.json_payload["gradient"] =
                serde_json::to_value(&num_grad).map_err(|e| EngineError::Io(e.to_string()))?;
            base.json_payload["solvation_gradient_mode"] = json!("numerical_central_difference");
            base.json_payload["solvation_gradient_step_bohr"] = json!(step);
        }
        base.gradient = Some(num_grad);
        return Ok(base);
    }
    let (basis, mol_eff, basis_name, deck_mol, pcm_solver, budget) = {
        let _setup =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::SetupAndBasis);
        let basis = load_deck_basis(deck, molecule)?;
        let mol_eff = molecule_with_ecps(&basis, molecule)?;
        let basis_name = basis.name.clone();
        let deck_mol = deck_with_molecule(deck, &mol_eff);
        let pcm_solver = build_pcm_solver(&mol_eff, &basis, deck)?;
        let budget = RuntimeResourceBudget::from_deck_and_backend(deck, backend);
        (basis, mol_eff, basis_name, deck_mol, pcm_solver, budget)
    };
    let ext_pot: Option<&dyn ExternalPotential> =
        pcm_solver.as_ref().map(|p| p as &dyn ExternalPotential);

    let eri_cache_budget_bytes = deck
        .scf_config
        .eri_cache_budget_bytes
        .or(Some(budget.effective_ram_bytes / 2));
    let (df_jk_opt, df_aux_name): (Option<DfIntegrals>, Option<String>) =
        if let Some(df_mode) = deck.df_mode {
            let role = if matches!(df_mode, DensityFittingMode::RiMp2) {
                "rifit"
            } else {
                "jkfit"
            };
            let aux_name = deck
                .aux_basis
                .clone()
                .unwrap_or_else(|| default_aux_basis_for(&basis_name, role).to_string());
            let aux_basis = load_builtin_aux_basis(&aux_name, &mol_eff, None)?;
            let df_int = DfIntegrals::build(
                &basis,
                &aux_basis,
                DEFAULT_DF_SCHWARZ_TOL,
                DEFAULT_DF_METRIC_CUTOFF,
                eri_cache_budget_bytes,
            )?;
            (Some(df_int), Some(aux_name))
        } else {
            (None, None)
        };
    match deck.method {
        CalculationMethod::Rhf => {
            let rhf_cfg = scf_core::RhfConfig {
                eri_cache_budget_bytes,
                reuse_guess: reuse_guess.cloned(),
                ..deck.scf_config.clone()
            };
            let rhf = run_rhf_with_ext_and_df(
                &mol_eff,
                &basis,
                backend,
                &rhf_cfg,
                ext_pot,
                df_jk_opt.as_ref(),
                cancel,
                |c| {
                    if let Some(ctr) = ctrl {
                        let _ = ctr.wait_if_paused(false);
                    }
                    on_progress(ProgressEvent::ScfCycle(c));
                },
            )?;
            let mut energy_ha = rhf.total_energy_ha;
            let mut gradient = if need_grad {
                Some(rhf_gradient(
                    &mol_eff,
                    &basis,
                    &rhf,
                    deck.scf_config.eri_threshold,
                )?)
            } else {
                None
            };
            let (log_text, fchk_text, json_payload, checkpoint) = if need_outputs {
                let _io = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::IoAndLogging,
                );
                let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
                let fchk_text = Some(format_fchk(
                    &deck.title,
                    &basis_name,
                    &mol_eff,
                    &basis,
                    &rhf,
                ));
                let mut json_payload =
                    serde_json::to_value(&rhf).map_err(|e| EngineError::Io(e.to_string()))?;
                apply_post_scf_properties(
                    &mol_eff,
                    &basis,
                    deck,
                    &rhf.density_matrix,
                    None,
                    Some(&rhf),
                    None,
                    need_grad,
                    &mut gradient,
                    &mut energy_ha,
                    &mut log_text,
                    &mut json_payload,
                )?;
                json_payload["total_energy_ha"] = json!(energy_ha);
                if let Some(g) = &gradient {
                    json_payload["gradient"] =
                        serde_json::to_value(g).map_err(|e| EngineError::Io(e.to_string()))?;
                }
                if let Some(p) = &pcm_solver {
                    json_payload["pcm"] = json!({
                        "kind": format!("{:?}", p.config.kind),
                        "solvent": p.config.solvent_name,
                        "eps": p.config.dielectric_eps,
                        "n_tesserae": p.n_tesserae,
                    });
                }
                let checkpoint = Some(NativeCheckpoint::new(
                    &deck.title,
                    &deck.route_line,
                    &basis_name,
                    mol_eff,
                    basis,
                    rhf.clone(),
                ));
                (log_text, fchk_text, json_payload, checkpoint)
            } else {
                (String::new(), None, Value::Null, None)
            };
            let n_cycles = rhf.cycles.len();
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: rhf.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: format!("E(RHF), {n_cycles} cycles"),
                n_cycles,
                reuse_guess: Some(scf_core::OrbitalReuseGuess {
                    c_occ_alpha: scf_core::extract_occupied_block(
                        &rhf.mo_coefficients,
                        rhf.n_basis,
                        rhf.n_independent,
                        rhf.n_occ,
                    ),
                    c_occ_beta: None,
                }),
            })
        }
        CalculationMethod::Uhf => {
            let uhf_cfg = UhfConfig {
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                mix_homo_lumo: deck.mix_homo_lumo,
                adaptive_stabilization: deck.scf_config.adaptive_stabilization,
                eri_cache_budget_bytes,
                reuse_guess: reuse_guess.cloned(),
            };
            let uhf =
                run_uhf_with_ext(&mol_eff, &basis, backend, &uhf_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mut energy_ha = uhf.total_energy_ha;
            let mut gradient = if need_grad {
                Some(uhf_gradient(&mol_eff, &basis, &uhf, uhf_cfg.eri_threshold)?)
            } else {
                None
            };
            let p_tot: Vec<f64> = uhf
                .alpha_density_matrix
                .iter()
                .zip(&uhf.beta_density_matrix)
                .map(|(a, b)| a + b)
                .collect();
            let mut log_text = format_log_uhf(&deck_mol, &basis, backend.capabilities(), &uhf);
            let fchk_text = Some(format_fchk_uhf(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &uhf,
            ));
            let mut json_payload =
                serde_json::to_value(&uhf).map_err(|e| EngineError::Io(e.to_string()))?;
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &p_tot,
                Some((&uhf.alpha_density_matrix, &uhf.beta_density_matrix)),
                None,
                None,
                need_grad,
                &mut gradient,
                &mut energy_ha,
                &mut log_text,
                &mut json_payload,
            )?;
            json_payload["total_energy_ha"] = json!(energy_ha);
            if let Some(g) = &gradient {
                json_payload["gradient"] =
                    serde_json::to_value(g).map_err(|e| EngineError::Io(e.to_string()))?;
            }
            let n_cycles = uhf.cycles.len();
            let summary_label = format!(
                "E(UHF), <S^2>={:.4}, {n_cycles} cycles",
                uhf.s_squared_expectation
            );
            let checkpoint = Some(NativeCheckpoint::from_uhf(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                &uhf,
            ));
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: uhf.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label,
                n_cycles,
                reuse_guess: Some(scf_core::OrbitalReuseGuess {
                    c_occ_alpha: scf_core::extract_occupied_block(
                        &uhf.alpha_mo_coefficients,
                        uhf.n_basis,
                        uhf.n_independent,
                        uhf.n_alpha,
                    ),
                    c_occ_beta: Some(scf_core::extract_occupied_block(
                        &uhf.beta_mo_coefficients,
                        uhf.n_basis,
                        uhf.n_independent,
                        uhf.n_beta,
                    )),
                }),
            })
        }
        CalculationMethod::Rohf => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            let rohf_cfg = RohfConfig {
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                eri_cache_budget_bytes: deck.scf_config.eri_cache_budget_bytes.or_else(|| {
                    Some(
                        RuntimeResourceBudget::from_deck_and_backend(deck, backend)
                            .effective_ram_bytes
                            / 2,
                    )
                }),
            };
            let rohf =
                run_rohf_with_ext(&mol_eff, &basis, backend, &rohf_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mut energy_ha = rohf.total_energy_ha;
            let mut gradient = if need_grad {
                Some(rohf_gradient(
                    &mol_eff,
                    &basis,
                    &rohf,
                    rohf_cfg.eri_threshold,
                )?)
            } else {
                None
            };
            let p_tot: Vec<f64> = rohf
                .alpha_density_matrix
                .iter()
                .zip(&rohf.beta_density_matrix)
                .map(|(a, b)| a + b)
                .collect();
            let mut json_payload =
                serde_json::to_value(&rohf).map_err(|e| EngineError::Io(e.to_string()))?;
            let mut log_text = format_log_rohf(&deck_mol, &basis, backend.capabilities(), &rohf);
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &p_tot,
                Some((&rohf.alpha_density_matrix, &rohf.beta_density_matrix)),
                None,
                None,
                false,
                &mut gradient,
                &mut energy_ha,
                &mut log_text,
                &mut json_payload,
            )?;
            json_payload["total_energy_ha"] = json!(energy_ha);
            if let Some(g) = &gradient {
                json_payload["gradient"] =
                    serde_json::to_value(g).map_err(|e| EngineError::Io(e.to_string()))?;
            }
            let fchk_text = Some(format_fchk_rohf(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &rohf,
            ));
            let n_cycles = rohf.cycles.len();
            let checkpoint = Some(NativeCheckpoint::from_rohf(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                &rohf,
            ));
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: rohf.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: format!("E(ROHF), {n_cycles} cycles"),
                n_cycles,
                reuse_guess: None,
            })
        }
        CalculationMethod::Dft {
            functional,
            unrestricted,
        } => {
            let libxc_loaded = if let Some(ref lx_spec) = deck.libxc_spec {
                let lx = std::sync::Arc::new(dft_core::LibxcFunctional::from_spec(lx_spec)?);
                Some(lx)
            } else {
                None
            };
            let xc_display_name = libxc_loaded.as_ref().map_or_else(
                || functional.name().to_string(),
                |l| dft_core::XcFunctionalSpec::name(l.as_ref()).to_string(),
            );
            let libxc_ver = libxc_loaded.as_ref().map(|l| l.version().to_string());
            let custom_xc = libxc_loaded
                .map(|l| dft_core::CustomXc(l as std::sync::Arc<dyn dft_core::XcFunctionalSpec>));
            let dft_cfg = DftConfig {
                functional,
                custom_xc,
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                eri_cache_budget_bytes,
                reuse_guess: reuse_guess.cloned(),
                ao_cache_budget_bytes: Some(budget.effective_ram_bytes / 4),
                ao_screen_threshold: None,
                grid_ramp: !deck.dft_grid_explicit
                    && deck.dft_grid == dft_core::GridLevel::UltraFine
                    && dft_core::ks::grid_ramp_enabled(),
            };
            let (mut dft, artifacts) = if unrestricted {
                run_uks_with_artifacts(&mol_eff, &basis, backend, &dft_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?
            } else {
                run_rks_with_artifacts_and_df(
                    &mol_eff,
                    &basis,
                    backend,
                    &dft_cfg,
                    ext_pot,
                    df_jk_opt.as_ref(),
                    cancel,
                    |c| on_progress(ProgressEvent::ScfCycle(c)),
                )?
            };
            let d3 = if let Some(ref d3b) = d3_backend {
                let damping = match deck.dispersion_scheme.as_deref() {
                    Some("d3zero") => dispersion::DampingScheme::Zero,
                    Some("d3bj-atm") => dispersion::DampingScheme::RationalBjAtm,
                    Some("d3zero-atm") => dispersion::DampingScheme::ZeroAtm,
                    _ => dispersion::DampingScheme::RationalBj,
                };
                let mut nums = Vec::with_capacity(mol_eff.atoms.len());
                let mut pos = Vec::with_capacity(mol_eff.atoms.len());
                let mut real_idx = Vec::with_capacity(mol_eff.atoms.len());
                for (ai, a) in mol_eff.atoms.iter().enumerate() {
                    if a.element.atomic_number > 0 {
                        nums.push(i32::from(a.element.atomic_number));
                        pos.push(a.position_bohr.0);
                        real_idx.push(ai);
                    }
                }
                use dispersion::DispersionBackend;
                let sdftd3_key = dispersion::map_functional_for_sdftd3(&xc_display_name, damping)?;
                let out = d3b.energy_and_gradient(&nums, &pos, sdftd3_key, damping)?;
                let mut full_grad = vec![[0.0_f64; 3]; mol_eff.atoms.len()];
                for (ri, &ai) in real_idx.iter().enumerate() {
                    full_grad[ai] = out.gradient_ha_per_bohr[ri];
                }
                Some((out, full_grad))
            } else {
                None
            };
            let d4 = if let (Some(d4b), Some(variant)) = (&d4_backend, d4_variant) {
                let mut nums = Vec::with_capacity(mol_eff.atoms.len());
                let mut pos = Vec::with_capacity(mol_eff.atoms.len());
                let mut real_idx = Vec::with_capacity(mol_eff.atoms.len());
                for (ai, a) in mol_eff.atoms.iter().enumerate() {
                    if a.element.atomic_number > 0 {
                        nums.push(i32::from(a.element.atomic_number));
                        pos.push(a.position_bohr.0);
                        real_idx.push(ai);
                    }
                }
                let d4_key = dispersion::map_functional_for_dftd4(&xc_display_name)?;
                let out = d4b.energy_and_gradient(
                    &nums,
                    &pos,
                    f64::from(mol_eff.charge.0),
                    d4_key,
                    variant,
                )?;
                let mut full_grad = vec![[0.0_f64; 3]; mol_eff.atoms.len()];
                for (ri, &ai) in real_idx.iter().enumerate() {
                    full_grad[ai] = out.gradient_ha_per_bohr[ri];
                }
                Some((out, full_grad, variant))
            } else {
                None
            };
            let wb97xd_disp_res = if matches!(functional, dft_core::XcFunctional::Wb97xd)
                && std::env::var_os("OPENQC_WB97XD_DISP").is_some_and(|v| v == "1")
            {
                let zs: Vec<u8> = mol_eff
                    .atoms
                    .iter()
                    .map(|a| a.element.atomic_number)
                    .collect();
                let pos: Vec<[f64; 3]> = mol_eff.atoms.iter().map(|a| a.position_bohr.0).collect();
                Some(dft_core::compute_wb97xd_dispersion(&zs, &pos)?)
            } else {
                None
            };
            if let Some((ref d3_res, _)) = d3 {
                dft.total_energy_ha += d3_res.energy_ha;
            }
            if let Some((ref d4_res, _, _)) = d4 {
                dft.total_energy_ha += d4_res.energy_ha;
            }
            if let Some(ref wd) = wb97xd_disp_res {
                dft.total_energy_ha += wd.energy_ha;
            }
            let mut energy_ha = dft.total_energy_ha;
            let stopped_by_request =
                !dft.converged && quantum_types::heartbeat::stop_after_cycles_limit().is_some();
            let mut gradient = if need_grad && !stopped_by_request {
                let mut g = dft_gradient_with_artifacts(
                    &mol_eff,
                    &basis,
                    &dft,
                    &artifacts.grid,
                    &artifacts.schwarz,
                    dft_cfg.eri_threshold,
                )?;
                if let Some((_, ref d3_grad)) = d3 {
                    let mut combined = g.gradient_ha_per_bohr;
                    for (a, ga) in combined.iter_mut().enumerate() {
                        ga[0] += d3_grad[a][0];
                        ga[1] += d3_grad[a][1];
                        ga[2] += d3_grad[a][2];
                    }
                    g = NuclearGradient::from_atom_grads(combined);
                }
                if let Some((_, ref d4_grad, _)) = d4 {
                    let mut combined = g.gradient_ha_per_bohr;
                    for (a, ga) in combined.iter_mut().enumerate() {
                        ga[0] += d4_grad[a][0];
                        ga[1] += d4_grad[a][1];
                        ga[2] += d4_grad[a][2];
                    }
                    g = NuclearGradient::from_atom_grads(combined);
                }
                if let Some(ref wd) = wb97xd_disp_res {
                    let mut combined = g.gradient_ha_per_bohr;
                    for (a, ga) in combined.iter_mut().enumerate() {
                        ga[0] += wd.gradient_ha_per_bohr[a][0];
                        ga[1] += wd.gradient_ha_per_bohr[a][1];
                        ga[2] += wd.gradient_ha_per_bohr[a][2];
                    }
                    g = NuclearGradient::from_atom_grads(combined);
                }
                Some(g)
            } else {
                None
            };
            let n_cycles = dft.cycles.len();
            let (log_text, fchk_text, json_payload, checkpoint) = if need_outputs {
                let _io = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::IoAndLogging,
                );
                let rhf_equiv = if !unrestricted {
                    Some(dft_to_rhf_shim(&dft))
                } else {
                    None
                };
                let mut log_text = format_log_dft(&deck_mol, &basis, backend.capabilities(), &dft);
                if let Some(ref lv) = libxc_ver {
                    log_text.push_str(&format!(
                        "\nXC backend: libxc {lv} (functional: {xc_display_name})\n"
                    ));
                } else if let Some(ref wd) = wb97xd_disp_res {
                    log_text.push_str(&format!(
                        "\nwB97X-D empirical dispersion (Chai & Head-Gordon 2008, OPENQC_WB97XD_DISP=1): E(disp) = {:.12} Eh\n",
                        wd.energy_ha
                    ));
                } else if matches!(functional, dft_core::XcFunctional::Wb97xd) {
                    log_text.push_str(
                        "\nwB97X-D: exchange-correlation part only; the empirical dispersion term is NOT included\n",
                    );
                }
                if let Some((ref d3_res, _)) = d3 {
                    log_text.push_str(&format!(
                        "\nEmpirical dispersion: {}, {}, library s-dftd3 {}, E(disp) = {:.12} Eh\n",
                        d3_res.damping.label(),
                        d3_res.damping.atm_note(),
                        d3_res.library_version,
                        d3_res.energy_ha
                    ));
                }
                if let Some((ref d4_res, _, variant)) = d4 {
                    log_text.push_str(&format!(
                        "\nEmpirical dispersion: {}, {}, library dftd4 {}, E(disp) = {:.12} Eh\n",
                        variant.label(),
                        if variant.mbd() {
                            "with three-body ATM term"
                        } else {
                            "no three-body term"
                        },
                        d4_res.library_version,
                        d4_res.energy_ha
                    ));
                }
                if backend.capabilities().backend != compute_backend::BackendKind::CpuReference {
                    log_text.push_str(
                        "\nNote: DFT XC evaluation runs on CPU (per-batch GPU XC transfers disabled).\n",
                    );
                }
                let fchk_text = Some(format_fchk_dft(
                    &deck.title,
                    &basis_name,
                    &mol_eff,
                    &basis,
                    &dft,
                ));
                let mut json_payload =
                    serde_json::to_value(&dft).map_err(|e| EngineError::Io(e.to_string()))?;
                if let Some(ref wd) = wb97xd_disp_res {
                    json_payload["wb97xd_dispersion_energy_ha"] = serde_json::json!(wd.energy_ha);
                }
                let total_dens = dft_total_density(&dft);
                let ab_opt = dft
                    .beta_density_matrix
                    .as_deref()
                    .map(|b| (dft.alpha_density_matrix.as_slice(), b));
                apply_post_scf_properties(
                    &mol_eff,
                    &basis,
                    deck,
                    &total_dens,
                    ab_opt,
                    rhf_equiv.as_ref(),
                    if unrestricted { None } else { Some(&dft) },
                    need_grad,
                    &mut gradient,
                    &mut energy_ha,
                    &mut log_text,
                    &mut json_payload,
                )?;
                json_payload["total_energy_ha"] = json!(energy_ha);
                if let Some(g) = &gradient {
                    json_payload["gradient"] =
                        serde_json::to_value(g).map_err(|e| EngineError::Io(e.to_string()))?;
                }
                if let Some((ref d3_res, _)) = d3 {
                    json_payload["dispersion_energy_ha"] = json!(d3_res.energy_ha);
                    json_payload["dispersion_method"] = json!(d3_res.damping.label());
                    json_payload["dispersion_damping"] = json!(d3_res.damping.label());
                    json_payload["dispersion_atm"] = json!(d3_res.damping.is_atm());
                    json_payload["dispersion_library_version"] = json!(d3_res.library_version);
                    json_payload["d3bj"] =
                        serde_json::to_value(d3_res).map_err(|e| EngineError::Io(e.to_string()))?;
                }
                if let Some((ref d4_res, ref d4_grad, variant)) = d4 {
                    json_payload["dispersion_energy_ha"] = json!(d4_res.energy_ha);
                    json_payload["dispersion_method"] = json!(variant.label());
                    json_payload["dispersion_damping"] = json!(variant.label());
                    json_payload["dispersion_atm"] = json!(variant.mbd());
                    json_payload["dispersion_library_version"] = json!(d4_res.library_version);
                    json_payload["dispersion_gradient_ha_per_bohr"] = json!(d4_grad);
                }
                if let Some(ref lv) = libxc_ver {
                    json_payload["libxc_functional"] = json!(xc_display_name);
                    json_payload["libxc_version"] = json!(lv);
                }
                if let Some(p) = &pcm_solver {
                    json_payload["pcm"] = json!({
                        "kind": format!("{:?}", p.config.kind),
                        "solvent": p.config.solvent_name,
                        "eps": p.config.dielectric_eps,
                        "n_tesserae": p.n_tesserae,
                    });
                }
                let checkpoint = Some(NativeCheckpoint::from_dft(
                    &deck.title,
                    &deck.route_line,
                    &basis_name,
                    mol_eff,
                    basis,
                    &dft,
                ));
                (log_text, fchk_text, json_payload, checkpoint)
            } else {
                (String::new(), None, Value::Null, None)
            };
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: dft.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: if !dft.converged
                    && quantum_types::heartbeat::stop_after_cycles_limit().is_some()
                {
                    format!("stopped after {n_cycles} cycles by request")
                } else {
                    format!("E({}), {n_cycles} cycles", dft.functional.name())
                },
                n_cycles,
                reuse_guess: Some(scf_core::OrbitalReuseGuess {
                    c_occ_alpha: scf_core::extract_occupied_block(
                        &dft.alpha_mo_coefficients,
                        dft.n_basis,
                        dft.n_independent,
                        dft.n_alpha,
                    ),
                    c_occ_beta: if unrestricted {
                        dft.beta_mo_coefficients.as_ref().map(|cb| {
                            scf_core::extract_occupied_block(
                                cb,
                                dft.n_basis,
                                dft.n_independent,
                                dft.n_beta,
                            )
                        })
                    } else {
                        None
                    },
                }),
            })
        }
        CalculationMethod::Mp2 => {
            let rhf = run_rhf_with_ext(
                &mol_eff,
                &basis,
                backend,
                &deck.scf_config,
                ext_pot,
                cancel,
                |c| on_progress(ProgressEvent::ScfCycle(c)),
            )?;
            let mp2 = {
                let _ps =
                    quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::PostScf);
                if let Some(ref df_int) = df_jk_opt {
                    run_df_rmp2(df_int, &rhf)?
                } else {
                    run_rmp2(&basis, &rhf)?
                }
            };
            let mut energy_ha = mp2.total_energy_ha;
            let mut gradient = if need_grad {
                Some(rmp2_gradient(
                    &mol_eff,
                    &basis,
                    &rhf,
                    deck.scf_config.eri_threshold,
                )?)
            } else {
                None
            };
            let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
            append_mp2_section(&mut log_text, &mp2);
            let fchk_text = Some(format_fchk(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &rhf,
            ));
            let mut json_payload = json!({
                "rhf": rhf,
                "mp2": mp2,
                "total_energy_ha": energy_ha,
                "density_fitting": df_aux_name.as_deref().map(|a| json!({
                    "mode": format!("{:?}", deck.df_mode),
                    "aux_basis": a,
                })),
            });
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &rhf.density_matrix,
                None,
                Some(&rhf),
                None,
                need_grad,
                &mut gradient,
                &mut energy_ha,
                &mut log_text,
                &mut json_payload,
            )?;
            json_payload["total_energy_ha"] = json!(energy_ha);
            if let Some(ref g) = gradient {
                append_gradient_section(&mut log_text, &mol_eff, g);
                json_payload["gradient"] =
                    serde_json::to_value(g).map_err(|e| EngineError::Io(e.to_string()))?;
            }
            let n_cycles = rhf.cycles.len();
            let checkpoint = Some(NativeCheckpoint::new(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                rhf.clone(),
            ));
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: rhf.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: format!("E(RMP2) (E2={:.6} Eh)", mp2.mp2_correlation_energy_ha),
                n_cycles,
                reuse_guess: None,
            })
        }
        CalculationMethod::Ump2 => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            let uhf_cfg = UhfConfig {
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                mix_homo_lumo: deck.mix_homo_lumo,
                adaptive_stabilization: deck.scf_config.adaptive_stabilization,
                eri_cache_budget_bytes,
                reuse_guess: reuse_guess.cloned(),
            };
            let uhf =
                run_uhf_with_ext(&mol_eff, &basis, backend, &uhf_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mp2 = {
                let _ps =
                    quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::PostScf);
                run_ump2(&basis, &uhf)?
            };
            let mut energy_ha = mp2.total_energy_ha;
            let mut dummy_grad = None;
            let p_tot: Vec<f64> = uhf
                .alpha_density_matrix
                .iter()
                .zip(&uhf.beta_density_matrix)
                .map(|(a, b)| a + b)
                .collect();
            let mut log_text = format_log_uhf(&deck_mol, &basis, backend.capabilities(), &uhf);
            append_mp2_section(&mut log_text, &mp2);
            let fchk_text = Some(format_fchk_uhf(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &uhf,
            ));
            let mut json_payload = json!({
                "uhf": uhf,
                "mp2": mp2,
                "total_energy_ha": energy_ha,
            });
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &p_tot,
                Some((&uhf.alpha_density_matrix, &uhf.beta_density_matrix)),
                None,
                None,
                false,
                &mut dummy_grad,
                &mut energy_ha,
                &mut log_text,
                &mut json_payload,
            )?;
            let n_cycles = uhf.cycles.len();
            let checkpoint = Some(NativeCheckpoint::from_uhf(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                &uhf,
            ));
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: uhf.dipole_au,
                gradient: None,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: format!("E(UMP2) (E2={:.6} Eh)", mp2.mp2_correlation_energy_ha),
                n_cycles,
                reuse_guess: None,
            })
        }
        CalculationMethod::Ccsd {
            triples,
            unrestricted,
        } => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            if unrestricted || mol_eff.multiplicity.0 > 1 {
                let uhf_cfg = UhfConfig {
                    max_cycles: deck.scf_config.max_cycles,
                    energy_tol: deck.scf_config.energy_tol,
                    density_rms_tol: deck.scf_config.density_rms_tol,
                    require_density_rms: deck.scf_config.require_density_rms,
                    commutator_tol: deck.scf_config.commutator_tol,
                    eri_threshold: deck.scf_config.eri_threshold,
                    overlap_threshold: deck.scf_config.overlap_threshold,
                    diis_subspace: deck.scf_config.diis_subspace,
                    guess: deck.scf_config.guess,
                    mix_homo_lumo: deck.mix_homo_lumo,
                    adaptive_stabilization: deck.scf_config.adaptive_stabilization,
                    eri_cache_budget_bytes,
                    reuse_guess: None,
                };
                let uhf =
                    run_uhf_with_ext(&mol_eff, &basis, backend, &uhf_cfg, ext_pot, cancel, |c| {
                        on_progress(ProgressEvent::ScfCycle(c))
                    })?;
                let cc = {
                    let _ps = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::PostScf,
                    );
                    run_uhf_ccsd(&basis, &uhf, triples, 100, 1.0e-8)?
                };
                let mut log_text = format_log_uhf(&deck_mol, &basis, backend.capabilities(), &uhf);
                append_ccsd_section(&mut log_text, &cc);
                let json_payload = json!({
                    "uhf": uhf,
                    "ccsd": cc,
                    "total_energy_ha": cc.total_energy_ha,
                });
                let label = if triples { "UCCSD(T)" } else { "UCCSD" };
                let n_cycles = cc.iterations;
                let checkpoint = Some(NativeCheckpoint::from_uhf(
                    &deck.title,
                    &deck.route_line,
                    &basis_name,
                    mol_eff,
                    basis,
                    &uhf,
                ));
                Ok(SinglePointEval {
                    energy_ha: cc.total_energy_ha,
                    dipole_au: uhf.dipole_au,
                    gradient: None,
                    log_text,
                    fchk_text: None,
                    checkpoint,
                    json_payload,
                    summary_label: format!("E({label}), {n_cycles} iters"),
                    n_cycles,
                    reuse_guess: None,
                })
            } else {
                let rhf = run_rhf_with_ext(
                    &mol_eff,
                    &basis,
                    backend,
                    &deck.scf_config,
                    ext_pot,
                    cancel,
                    |c| on_progress(ProgressEvent::ScfCycle(c)),
                )?;
                let cc = {
                    let _ps = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::PostScf,
                    );
                    run_rhf_ccsd(&basis, &rhf, triples, 100, 1.0e-8)?
                };
                let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
                append_ccsd_section(&mut log_text, &cc);
                let json_payload = json!({
                    "rhf": rhf,
                    "ccsd": cc,
                    "total_energy_ha": cc.total_energy_ha,
                });
                let label = if triples { "CCSD(T)" } else { "CCSD" };
                let n_cycles = cc.iterations;
                let checkpoint = Some(NativeCheckpoint::new(
                    &deck.title,
                    &deck.route_line,
                    &basis_name,
                    mol_eff,
                    basis,
                    rhf.clone(),
                ));
                Ok(SinglePointEval {
                    energy_ha: cc.total_energy_ha,
                    dipole_au: rhf.dipole_au,
                    gradient: None,
                    log_text,
                    fchk_text: None,
                    checkpoint,
                    json_payload,
                    summary_label: format!("E({label}), {n_cycles} iters"),
                    n_cycles,
                    reuse_guess: None,
                })
            }
        }
        CalculationMethod::Casscf {
            n_electrons,
            n_orbitals,
        } => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            let rhf = run_rhf_with_ext(
                &mol_eff,
                &basis,
                backend,
                &deck.scf_config,
                ext_pot,
                cancel,
                |c| on_progress(ProgressEvent::ScfCycle(c)),
            )?;
            let cas = run_casscf(&mol_eff, &basis, &rhf, n_electrons, n_orbitals, 80, 1.0e-7)?;
            let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
            append_casscf_section(&mut log_text, &cas);
            let json_payload = json!({
                "rhf": rhf,
                "casscf": cas,
                "total_energy_ha": cas.total_energy_ha,
            });
            let n_cycles = cas.macro_iterations;
            let checkpoint = Some(NativeCheckpoint::new(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                rhf.clone(),
            ));
            Ok(SinglePointEval {
                energy_ha: cas.total_energy_ha,
                dipole_au: rhf.dipole_au,
                gradient: None,
                log_text,
                fchk_text: None,
                checkpoint,
                json_payload,
                summary_label: format!("CASSCF({n_electrons},{n_orbitals})"),
                n_cycles,
                reuse_guess: None,
            })
        }
        CalculationMethod::Cis { n_states } => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            let rhf = run_rhf_with_ext(
                &mol_eff,
                &basis,
                backend,
                &deck.scf_config,
                ext_pot,
                cancel,
                |c| on_progress(ProgressEvent::ScfCycle(c)),
            )?;
            let cis = run_cis(&mol_eff, &basis, backend, &rhf, n_states)?;
            let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
            append_cis_section(&mut log_text, &cis);
            let fchk_text = Some(format_fchk(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &rhf,
            ));
            let json_payload = json!({
                "rhf": rhf,
                "cis": cis,
                "total_energy_ha": rhf.total_energy_ha,
            });
            let n_cycles = rhf.cycles.len();
            let summary_label = format!(
                "CIS({} states, S1={:.4} eV)",
                cis.states.len(),
                cis.states.first().map_or(0.0, |s| s.excitation_energy_ev)
            );
            let checkpoint = Some(NativeCheckpoint::new(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                rhf.clone(),
            ));
            Ok(SinglePointEval {
                energy_ha: rhf.total_energy_ha,
                dipole_au: rhf.dipole_au,
                gradient: None,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label,
                n_cycles,
                reuse_guess: None,
            })
        }
        CalculationMethod::Tddft {
            functional,
            tda,
            n_states,
        } => {
            if need_grad {
                ensure_gradient_supported(deck)?;
            }
            let dft_cfg = DftConfig {
                functional,
                custom_xc: None,
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                require_density_rms: deck.scf_config.require_density_rms,
                commutator_tol: deck.scf_config.commutator_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                eri_cache_budget_bytes: deck.scf_config.eri_cache_budget_bytes.or_else(|| {
                    Some(
                        RuntimeResourceBudget::from_deck_and_backend(deck, backend)
                            .effective_ram_bytes
                            / 2,
                    )
                }),
                reuse_guess: None,
                ao_cache_budget_bytes: Some(
                    RuntimeResourceBudget::from_deck_and_backend(deck, backend).effective_ram_bytes
                        / 4,
                ),
                ao_screen_threshold: None,
                grid_ramp: false,
            };
            let rks =
                run_rks_with_ext(&mol_eff, &basis, backend, &dft_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mode = if tda {
                TddftMode::Tda
            } else {
                TddftMode::FullRpa
            };
            let td = run_tddft(
                &mol_eff,
                &basis,
                backend,
                &rks,
                dft_cfg.grid,
                mode,
                n_states,
            )?;
            let mut log_text = format_log_dft(&deck_mol, &basis, backend.capabilities(), &rks);
            append_cis_section(&mut log_text, &td);
            let fchk_text = Some(format_fchk_dft(
                &deck.title,
                &basis_name,
                &mol_eff,
                &basis,
                &rks,
            ));
            let json_payload = json!({
                "rks": rks,
                "tddft": td,
                "total_energy_ha": rks.total_energy_ha,
            });
            let n_cycles = rks.cycles.len();
            let summary_label = format!(
                "TD-{}({:?}, {} states, S1={:.4} eV)",
                functional.name(),
                mode,
                td.states.len(),
                td.states.first().map_or(0.0, |s| s.excitation_energy_ev)
            );
            let checkpoint = Some(NativeCheckpoint::from_dft(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                &rks,
            ));
            Ok(SinglePointEval {
                energy_ha: rks.total_energy_ha,
                dipole_au: rks.dipole_au,
                gradient: None,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label,
                n_cycles,
                reuse_guess: None,
            })
        }
    }
}

/// Parse cube grid density preset (`coarse`, `medium`, `fine`).
pub fn parse_grid_quality(s: &str) -> Result<CubeGridQuality> {
    match s.to_ascii_lowercase().as_str() {
        "coarse" => Ok(CubeGridQuality::Coarse),
        "medium" => Ok(CubeGridQuality::Medium),
        "fine" => Ok(CubeGridQuality::Fine),
        _ => Err(EngineError::UnsupportedFeature(format!(
            "unknown cube grid '{s}' (expected coarse, medium, fine)"
        ))),
    }
}

/// Parse cube scalar property specifier (`density`, `spin`, `esp`, `homo`, `lumo`, `mo=N`).
pub fn parse_cube_kind(s: &str, n_occ: usize) -> Result<CubeKind> {
    let low = s.to_ascii_lowercase();
    if low == "density" {
        Ok(CubeKind::Density)
    } else if low == "spin" || low == "spindensity" {
        Ok(CubeKind::SpinDensity)
    } else if low == "esp" || low == "potential" || low == "potential=scf" {
        Ok(CubeKind::PotentialScf)
    } else if low == "homo" {
        Ok(CubeKind::MolecularOrbital(n_occ.saturating_sub(1)))
    } else if low == "lumo" {
        Ok(CubeKind::MolecularOrbital(n_occ))
    } else if let Some(n_str) = low.strip_prefix("mo=") {
        let one_based: usize = n_str
            .parse()
            .map_err(|_| EngineError::InvalidGeometry(format!("invalid MO index '{n_str}'")))?;
        if one_based == 0 {
            return Err(EngineError::InvalidGeometry(
                "MO index is 1-based (>= 1)".into(),
            ));
        }
        Ok(CubeKind::MolecularOrbital(one_based - 1))
    } else {
        Err(EngineError::UnsupportedFeature(format!(
            "unsupported cube kind '{s}' (expected density, spin, homo, lumo, mo=N)"
        )))
    }
}

#[cfg(test)]
pub(crate) static TEST_SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

#[cfg(test)]
mod acceptance_tests {
    use super::*;

    #[test]
    fn nprocshared_6_runs_and_reports_6_threads() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "%mem=2GB\n%nprocshared=6\n#P RHF/STO-3G\n\nH2 NProc6\n\n0 1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n\n";
        let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let budget = RuntimeResourceBudget::from_deck_and_backend(&steps[0], backend.as_ref());
        let expected_threads = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .min(6);
        assert_eq!(budget.effective_threads, expected_threads);

        let inside_threads = budget
            .run_in_thread_pool(|| Ok(rayon::current_num_threads()))
            .expect("thread pool");
        assert_eq!(inside_threads, expected_threads);

        let log_path = std::env::temp_dir().join("openqc_nproc6_acceptance.log");
        let opts = ExecutionOptions {
            log_path: Some(log_path.clone()),
            ..Default::default()
        };
        let mut noop = |_: ProgressEvent<'_>| {};
        let executed = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            None,
            &opts,
            &mut noop,
        )
        .expect("execute");
        let txt = std::fs::read_to_string(&log_path).expect("read log");
        assert!(txt.contains(&format!("Threads: {expected_threads}")));
        assert!(txt.contains(&format!("Requested vCPUs: {expected_threads}")));
        assert_eq!(
            txt.matches("OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT")
                .count(),
            1
        );
        assert!(executed.streamed_to_log);
        let _ = std::fs::remove_file(&log_path);
    }

    #[test]
    fn completed_cancelled_and_failed_logs_end_with_exactly_one_telemetry_report() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "%mem=1GB\n%nprocshared=2\n#P RHF/STO-3G\n\nH2 CancelFail\n\n0 1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n\n";
        let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");

        // 1. Cancelled
        let cancel_log = std::env::temp_dir().join("openqc_cancel_acceptance.log");
        let ctrl = ExecutionControl::default();
        ctrl.cancel.store(true, Ordering::SeqCst);
        let opts_cancel = ExecutionOptions {
            log_path: Some(cancel_log.clone()),
            ..Default::default()
        };
        let mut noop = |_: ProgressEvent<'_>| {};
        let res = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            Some(&ctrl),
            &opts_cancel,
            &mut noop,
        );
        assert!(matches!(res, Err(EngineError::Cancelled)));
        let cancel_txt = std::fs::read_to_string(&cancel_log).expect("read cancel log");
        assert!(cancel_txt.contains("Job cancelled by user"));
        assert!(cancel_txt.contains("Status: Cancelled"));
        assert_eq!(
            cancel_txt
                .matches("OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT")
                .count(),
            1
        );
        let _ = std::fs::remove_file(&cancel_log);

        // 2. Failed (unsupported basis)
        let bad_gjf = "%mem=1GB\n%nprocshared=2\n#P RHF/NONEXISTENT_BASIS_XYZ\n\nH2 Fail\n\n0 1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n\n";
        if let Ok(bad_steps) = input_parser::parse_multi_step_gjf(bad_gjf) {
            let fail_log = std::env::temp_dir().join("openqc_fail_acceptance.log");
            let opts_fail = ExecutionOptions {
                log_path: Some(fail_log.clone()),
                ..Default::default()
            };
            let res_fail = execute_multi_step_deck_with_options(
                &bad_steps,
                0,
                backend.as_ref(),
                None,
                &opts_fail,
                &mut noop,
            );
            assert!(res_fail.is_err());
            let fail_txt = std::fs::read_to_string(&fail_log).expect("read fail log");
            assert!(fail_txt.contains("Error termination of OpenQC"));
            assert!(fail_txt.contains("Status: Failed"));
            assert_eq!(
                fail_txt
                    .matches("OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT")
                    .count(),
                1
            );
            let _ = std::fs::remove_file(&fail_log);
        }
    }

    #[test]
    fn ecp_gradients_opt_freq_irc_return_unsupported_feature() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let backend = compute_backend::CpuReferenceBackend::detect();
        let mut noop = |_: ProgressEvent<'_>| {};
        for kw in ["Force", "Opt", "Freq", "IRC"] {
            let gjf = format!(
                "#P RHF/LANL2DZ {kw}\n\nHI ECP {kw}\n\n0 1\nI 0.0 0.0 0.0\nH 0.0 0.0 1.609\n\n"
            );
            let deck = input_parser::parse_gjf(&gjf).expect("parse HI LANL2DZ deck");
            let res = execute_deck(&deck, &backend, None, &mut noop);
            assert!(
                matches!(res, Err(EngineError::UnsupportedFeature(_))),
                "Expected UnsupportedFeature for HI/LANL2DZ {kw}, got {:?}",
                res.err()
            );
        }
    }

    #[test]
    fn stage_timings_block_and_sum_within_five_percent() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "#P RHF/6-31G(d)\n\nH2O Timings\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n";
        let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let log_path = std::env::temp_dir().join("openqc_stage_timings_test.log");
        let opts = ExecutionOptions {
            log_path: Some(log_path.clone()),
            ..Default::default()
        };
        let mut noop = |_: ProgressEvent<'_>| {};
        let executed = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            None,
            &opts,
            &mut noop,
        )
        .expect("execute");
        let txt = std::fs::read_to_string(&log_path).expect("read log");
        let _ = std::fs::remove_file(&log_path);
        assert!(txt.contains("STAGE TIMINGS"), "missing STAGE TIMINGS block");
        assert!(
            executed
                .telemetry_lines
                .iter()
                .any(|l| l.contains("STAGE TIMINGS")),
            "telemetry_lines missing STAGE TIMINGS"
        );
        let snap = latest_stage_timings().expect("latest_stage_timings");
        assert!(snap.enabled);
        assert!(snap.total_wall_secs > 0.0);
        let rel_gap =
            (snap.total_wall_secs - snap.summed_stage_wall_secs).abs() / snap.total_wall_secs;
        assert!(
            rel_gap <= 0.05,
            "stage times sum ({:.6} s) differs from total ({:.6} s) by {:.2}% (> 5%)",
            snap.summed_stage_wall_secs,
            snap.total_wall_secs,
            rel_gap * 100.0
        );
    }

    #[test]
    fn one_thread_busy_time_does_not_exceed_wall_time() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "%nprocshared=1\n#P RHF/6-31G(d)\n\nH2O 1T\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n";
        let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let opts = ExecutionOptions::default();
        let mut noop = |_: ProgressEvent<'_>| {};
        let _ = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            None,
            &opts,
            &mut noop,
        )
        .expect("execute");
        let snap = latest_stage_timings().expect("latest_stage_timings");
        assert!(
            snap.counters.peak_memory_bytes > 0,
            "expected non-zero peak_memory_bytes"
        );
        for st in &snap.stages {
            assert!(
                st.busy_secs <= st.wall_secs + 1.0e-5,
                "stage {} at 1T has busy_secs ({:.6}) > wall_secs ({:.6})",
                st.label,
                st.busy_secs,
                st.wall_secs
            );
        }
    }

    #[test]
    fn cuda_dft_runs_xc_on_cpu_and_logs_notice() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let Ok(backend) = compute_backend::create_compute_backend(BackendRequest::Cuda) else {
            return;
        };
        let gjf = "#P B3LYP/STO-3G\n\nH2O CUDA DFT\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n";
        let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        let opts = ExecutionOptions::default();
        let mut noop = |_: ProgressEvent<'_>| {};
        let executed = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            None,
            &opts,
            &mut noop,
        )
        .expect("execute");
        assert!(
            executed.log_text.contains("DFT XC evaluation runs on CPU"),
            "missing CPU XC notice in CUDA DFT log"
        );
        let snap = latest_stage_timings().expect("timings");
        assert!(snap.counters.cuda_h2d_bytes < 5_000_000);
    }

    #[test]
    fn eri_cache_matches_direct_across_methods() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let cases: &[(&str, &str)] = &[
            (
                "water_rhf_631gd",
                "#P RHF/6-31G(d)\n\nH2O RHF\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n",
            ),
            (
                "benzene_sto3g_rhf",
                "#P RHF/STO-3G\n\nC6H6 RHF\n\n0 1\nC 0.000000 1.396200 0.000000\nC 1.209145 0.698100 0.000000\nC 1.209145 -0.698100 0.000000\nC 0.000000 -1.396200 0.000000\nC -1.209145 -0.698100 0.000000\nC -1.209145 0.698100 0.000000\nH 0.000000 2.479200 0.000000\nH 2.147050 1.239600 0.000000\nH 2.147050 -1.239600 0.000000\nH 0.000000 -2.479200 0.000000\nH -2.147050 -1.239600 0.000000\nH -2.147050 1.239600 0.000000\n\n",
            ),
            (
                "ch3_uhf_sto3g",
                "#P UHF/STO-3G\n\nCH3 UHF\n\n0 2\nC 0.0 0.0 0.0\nH 1.079 0.0 0.0\nH -0.5395 0.934441 0.0\nH -0.5395 -0.934441 0.0\n\n",
            ),
            (
                "ch3_rohf_sto3g",
                "#P ROHF/STO-3G\n\nCH3 ROHF\n\n0 2\nC 0.0 0.0 0.0\nH 1.079 0.0 0.0\nH -0.5395 0.934441 0.0\nH -0.5395 -0.934441 0.0\n\n",
            ),
            (
                "water_b3lyp_631gd",
                "#P B3LYP/6-31G(d)\n\nH2O B3LYP\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n",
            ),
        ];

        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let opts = ExecutionOptions::default();

        for &(label, gjf) in cases {
            let steps_cached = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
            let mut noop = |_: ProgressEvent<'_>| {};
            let res_cached = execute_multi_step_deck_with_options(
                &steps_cached,
                0,
                backend.as_ref(),
                None,
                &opts,
                &mut noop,
            )
            .expect("cached run");
            let snap_cached = latest_stage_timings().expect("cached timings");
            assert!(
                snap_cached.counters.eri_cache_bytes > 0,
                "{label}: expected cached run to allocate ERI cache"
            );

            let mut steps_direct = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
            steps_direct[0].scf_config.eri_cache_budget_bytes = Some(0);
            let res_direct = execute_multi_step_deck_with_options(
                &steps_direct,
                0,
                backend.as_ref(),
                None,
                &opts,
                &mut noop,
            )
            .expect("direct run");
            let snap_direct = latest_stage_timings().expect("direct timings");
            assert_eq!(
                snap_direct.counters.eri_cache_bytes, 0,
                "{label}: expected forced direct run to have 0 cache bytes"
            );

            let e_cached = res_cached.total_energy_ha;
            let e_direct = res_direct.total_energy_ha;
            let diff = (e_cached - e_direct).abs();
            assert!(
                diff <= 1.0e-10,
                "{label}: cached ({e_cached:.12}) vs direct ({e_direct:.12}) diff = {diff:.3e} > 1e-10"
            );
        }
    }

    #[test]
    fn eri_cache_low_budget_falls_back_to_direct() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "#P RHF/6-31G(d)\n\nH2O low budget\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n";
        let mut steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
        steps[0].scf_config.eri_cache_budget_bytes = Some(1);
        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let opts = ExecutionOptions::default();
        let mut noop = |_: ProgressEvent<'_>| {};
        let res = execute_multi_step_deck_with_options(
            &steps,
            0,
            backend.as_ref(),
            None,
            &opts,
            &mut noop,
        )
        .expect("low budget run");
        let snap = latest_stage_timings().expect("timings");
        assert_eq!(snap.counters.eri_cache_bytes, 0);
        assert!(snap.counters.eri_cache_disabled_needed_bytes > 1);
        assert_eq!(snap.counters.eri_cache_disabled_budget_bytes, 1);
        let formatted = quantum_types::stage_timers::format_stage_timings_lines(&snap).join("\n");
        assert!(
            formatted.contains("ERI cache disabled: needs "),
            "expected disabled line in formatted timings, got:\n{formatted}"
        );
        assert!(
            formatted.contains(", budget 1"),
            "expected budget 1 in formatted timings, got:\n{formatted}"
        );
        assert!(res.total_energy_ha.is_finite());
    }

    #[test]
    fn orbital_reuse_opt_freq_uhf_and_rks_match_default_guess() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        struct EnvReset;
        impl Drop for EnvReset {
            fn drop(&mut self) {
                unsafe { std::env::remove_var("OPENQC_GUESS_REUSE") };
            }
        }
        let _reset = EnvReset;

        let backend =
            compute_backend::create_compute_backend(BackendRequest::Cpu).expect("cpu backend");
        let opts = ExecutionOptions::default();

        let cases: &[(&str, &str, bool)] = &[
            (
                "water_rhf_opt",
                "#P RHF/6-31G(d) Opt\n\nH2O Opt\n\n0 1\nO 0.0 0.0 0.12\nH 0.0 0.80 -0.48\nH 0.0 -0.80 -0.48\n\n",
                false,
            ),
            (
                "water_rhf_freq",
                "#P RHF/6-31G(d) Freq\n\nH2O Freq\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n\n",
                true,
            ),
            (
                "ch3_uhf_opt",
                "#P UHF/STO-3G Opt\n\nCH3 Opt\n\n0 2\nC 0.0 0.0 0.05\nH 1.12 0.0 0.0\nH -0.56 0.97 0.0\nH -0.56 -0.97 0.0\n\n",
                false,
            ),
            (
                "water_b3lyp_opt",
                "#P B3LYP/6-31G(d) Opt\n\nH2O RKS Opt\n\n0 1\nO 0.0 0.0 0.12\nH 0.0 0.80 -0.48\nH 0.0 -0.80 -0.48\n\n",
                false,
            ),
        ];

        for &(label, gjf, is_freq) in cases {
            let steps = input_parser::parse_multi_step_gjf(gjf).expect("parse gjf");
            unsafe { std::env::set_var("OPENQC_GUESS_REUSE", "1") };
            let mut noop = |_: ProgressEvent<'_>| {};
            let res_on = execute_multi_step_deck_with_options(
                &steps,
                0,
                backend.as_ref(),
                None,
                &opts,
                &mut noop,
            )
            .expect("reuse enabled");

            unsafe { std::env::set_var("OPENQC_GUESS_REUSE", "0") };
            let res_off = execute_multi_step_deck_with_options(
                &steps,
                0,
                backend.as_ref(),
                None,
                &opts,
                &mut noop,
            )
            .expect("reuse disabled");

            let de = (res_on.total_energy_ha - res_off.total_energy_ha).abs();
            assert!(
                de <= 1.0e-8,
                "{label}: energy diff {de:.3e} > 1e-8 (on={}, off={})",
                res_on.total_energy_ha,
                res_off.total_energy_ha
            );

            if let (Some(g_on), Some(g_off)) = (&res_on.gradient_au, &res_off.gradient_au) {
                let max_dg = g_on
                    .iter()
                    .flatten()
                    .zip(g_off.iter().flatten())
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0_f64, f64::max);
                assert!(
                    max_dg <= 1.0e-7,
                    "{label}: max |dGrad| = {max_dg:.3e} > 1e-7"
                );
            }

            let mean_on = res_on.json_payload["mean_scf_cycles_per_point"]
                .as_f64()
                .expect("mean_scf_cycles_per_point");
            let mean_off = res_off.json_payload["mean_scf_cycles_per_point"]
                .as_f64()
                .expect("mean_scf_cycles_per_point");
            assert!(
                mean_on <= mean_off,
                "{label}: expected mean SCF cycles with reuse ({mean_on:.2}) <= without ({mean_off:.2})"
            );
            eprintln!(
                "[{label}] mean SCF cycles: reuse={mean_on:.2}, default={mean_off:.2}, dE={de:.2e}"
            );

            if is_freq {
                let modes_on = res_on.json_payload["modes"].as_array().expect("modes on");
                let modes_off = res_off.json_payload["modes"].as_array().expect("modes off");
                assert_eq!(modes_on.len(), modes_off.len());
                for (m1, m2) in modes_on.iter().zip(modes_off.iter()) {
                    let f1 = m1["frequency_cm1"].as_f64().expect("freq 1");
                    let f2 = m2["frequency_cm1"].as_f64().expect("freq 2");
                    let df = (f1 - f2).abs();
                    assert!(df <= 0.05, "{label}: freq diff {df:.4} > 0.05 cm^-1");
                }
            }
        }
    }

    #[test]
    fn split_scf_criteria_matches_verytight_reference_across_seven_molecules() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let backend = compute_backend::CpuReferenceBackend::detect();
        let sp_cases: Vec<(&str, &str, &str)> = vec![
            (
                "water_b3lyp",
                "# B3LYP/6-31G(d)\n\nwater\n\n0 1\nO 0.0 0.0 0.117297\nH 0.0 0.757200 -0.469169\nH 0.0 -0.757200 -0.469169\n",
                "# B3LYP/6-31G(d) SCF=VeryTight\n\nwater_vt\n\n0 1\nO 0.0 0.0 0.117297\nH 0.0 0.757200 -0.469169\nH 0.0 -0.757200 -0.469169\n",
            ),
            (
                "benzene_b3lyp",
                "# B3LYP/6-31G(d)\n\nbenzene\n\n0 1\nC 0.0 1.396 0.0\nC 1.208971 0.698 0.0\nC 1.208971 -0.698 0.0\nC 0.0 -1.396 0.0\nC -1.208971 -0.698 0.0\nC -1.208971 0.698 0.0\nH 0.0 2.482 0.0\nH 2.149475 1.241 0.0\nH 2.149475 -1.241 0.0\nH 0.0 -2.482 0.0\nH -2.149475 -1.241 0.0\nH -2.149475 1.241 0.0\n",
                "# B3LYP/6-31G(d) SCF=VeryTight\n\nbenzene_vt\n\n0 1\nC 0.0 1.396 0.0\nC 1.208971 0.698 0.0\nC 1.208971 -0.698 0.0\nC 0.0 -1.396 0.0\nC -1.208971 -0.698 0.0\nC -1.208971 0.698 0.0\nH 0.0 2.482 0.0\nH 2.149475 1.241 0.0\nH 2.149475 -1.241 0.0\nH 0.0 -2.482 0.0\nH -2.149475 -1.241 0.0\nH -2.149475 1.241 0.0\n",
            ),
            (
                "glycine_b3lyp",
                "# B3LYP/6-31G(d)\n\nglycine\n\n0 1\nN -1.318 0.222 0.0\nC -0.111 -0.503 0.0\nC 1.159 0.291 0.0\nO 1.138 1.513 0.0\nO 2.254 -0.503 0.0\nH -2.196 -0.307 0.0\nH -1.328 1.233 0.0\nH -0.101 -1.132 0.884\nH -0.101 -1.132 -0.884\nH 2.990 0.079 0.0\n",
                "# B3LYP/6-31G(d) SCF=VeryTight\n\nglycine_vt\n\n0 1\nN -1.318 0.222 0.0\nC -0.111 -0.503 0.0\nC 1.159 0.291 0.0\nO 1.138 1.513 0.0\nO 2.254 -0.503 0.0\nH -2.196 -0.307 0.0\nH -1.328 1.233 0.0\nH -0.101 -1.132 0.884\nH -0.101 -1.132 -0.884\nH 2.990 0.079 0.0\n",
            ),
            (
                "ch3_uhf",
                "# UHF/6-31G(d)\n\nch3\n\n0 2\nC 0.0 0.0 0.0\nH 1.079 0.0 0.0\nH -0.5395 0.934441 0.0\nH -0.5395 -0.934441 0.0\n",
                "# UHF/6-31G(d) SCF=VeryTight\n\nch3_vt\n\n0 2\nC 0.0 0.0 0.0\nH 1.079 0.0 0.0\nH -0.5395 0.934441 0.0\nH -0.5395 -0.934441 0.0\n",
            ),
            (
                "oh_minus_rhf",
                "# RHF/6-31G(d)\n\noh_minus\n\n-1 1\nO 0.0 0.0 0.0\nH 0.0 0.0 0.964\n",
                "# RHF/6-31G(d) SCF=VeryTight\n\noh_minus_vt\n\n-1 1\nO 0.0 0.0 0.0\nH 0.0 0.0 0.964\n",
            ),
            (
                "co_rhf_def2svp",
                "# RHF/def2-SVP\n\nco\n\n0 1\nC 0.0 0.0 0.0\nO 0.0 0.0 1.128\n",
                "# RHF/def2-SVP SCF=VeryTight\n\nco_vt\n\n0 1\nC 0.0 0.0 0.0\nO 0.0 0.0 1.128\n",
            ),
            (
                "hi_rhf_lanl2dz",
                "# RHF/LANL2DZ\n\nhi\n\n0 1\nH 0.0 0.0 0.0\nI 0.0 0.0 1.609\n",
                "# RHF/LANL2DZ SCF=VeryTight\n\nhi_vt\n\n0 1\nH 0.0 0.0 0.0\nI 0.0 0.0 1.609\n",
            ),
        ];

        let extract_props = |payload: &serde_json::Value| -> (usize, Vec<f64>, Vec<f64>) {
            let scf = payload
                .get("dft")
                .or_else(|| payload.get("rhf"))
                .or_else(|| payload.get("uhf"))
                .or_else(|| payload.get("rohf"))
                .unwrap_or(payload);
            let cyc = scf["cycles"].as_array().expect("cycles").len();
            let dip: Vec<f64> = scf["dipole_au"]
                .as_array()
                .expect("dipole_au")
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect();
            let mul: Vec<f64> = scf["mulliken_charges"]
                .as_array()
                .expect("mulliken_charges")
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect();
            (cyc, dip, mul)
        };

        for (label, gjf_sp, gjf_vt) in sp_cases {
            let mut deck_sp = input_parser::parse_gjf(gjf_sp).expect("parse sp");
            assert!(!deck_sp.scf_config.require_density_rms);
            assert_eq!(deck_sp.scf_config.energy_tol, 1.0e-9);
            assert_eq!(deck_sp.scf_config.commutator_tol, Some(1.0e-5));

            let deck_vt = input_parser::parse_gjf(gjf_vt).expect("parse vt");
            let mut deck_old = input_parser::parse_gjf(gjf_sp).expect("parse old");
            deck_old.scf_config.energy_tol = 1.0e-8;
            deck_old.scf_config.density_rms_tol = 1.0e-8;
            deck_old.scf_config.require_density_rms = true;
            deck_old.scf_config.commutator_tol = None;

            let res_sp = execute_deck(&deck_sp, &backend, None, &mut |_| {}).expect("run sp");
            let res_old = execute_deck(&deck_old, &backend, None, &mut |_| {}).expect("run old");
            let res_vt = execute_deck(&deck_vt, &backend, None, &mut |_| {}).expect("run vt");

            let e_sp = res_sp.json_payload["total_energy_ha"].as_f64().unwrap();
            let e_vt = res_vt.json_payload["total_energy_ha"].as_f64().unwrap();
            let de = (e_sp - e_vt).abs();
            assert!(de <= 1.0e-9, "{label}: |dE|={de:.3e} > 1e-9");

            let (cyc_sp, dip_sp, mul_sp) = extract_props(&res_sp.json_payload);
            let (cyc_old, _, _) = extract_props(&res_old.json_payload);
            let (cyc_vt, dip_vt, mul_vt) = extract_props(&res_vt.json_payload);

            let max_ddip = dip_sp
                .iter()
                .zip(dip_vt.iter())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);

            let max_dmul = mul_sp
                .iter()
                .zip(mul_vt.iter())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);

            eprintln!(
                "[SCF SPLIT {label}] sp={cyc_sp} cyc, old_default={cyc_old} cyc, verytight={cyc_vt} cyc | dE={de:.2e}, dDip={max_ddip:.2e}, dMul={max_dmul:.2e}"
            );
            assert!(
                max_ddip <= 5.0e-6,
                "{label}: max |dDip|={max_ddip:.3e} > 5e-6"
            );
            assert!(
                max_dmul <= 1.0e-5,
                "{label}: max |dMulliken|={max_dmul:.3e} > 1e-5"
            );
            let _ = &mut deck_sp;
        }

        // Tight-criteria Force check (water B3LYP/6-31G(d) Force vs SCF=VeryTight Force)
        let deck_force = input_parser::parse_gjf(
            "# B3LYP/6-31G(d) Force\n\nwater_f\n\n0 1\nO 0.0 0.0 0.117297\nH 0.0 0.757200 -0.469169\nH 0.0 -0.757200 -0.469169\n",
        )
        .unwrap();
        assert!(deck_force.scf_config.require_density_rms);
        assert_eq!(deck_force.scf_config.commutator_tol, Some(1.0e-6));
        let deck_force_vt = input_parser::parse_gjf(
            "# B3LYP/6-31G(d) Force SCF=VeryTight\n\nwater_f_vt\n\n0 1\nO 0.0 0.0 0.117297\nH 0.0 0.757200 -0.469169\nH 0.0 -0.757200 -0.469169\n",
        )
        .unwrap();
        let res_f = execute_deck(&deck_force, &backend, None, &mut |_| {}).unwrap();
        let res_f_vt = execute_deck(&deck_force_vt, &backend, None, &mut |_| {}).unwrap();
        let g1 = res_f.gradient_au.as_ref().expect("force gradient");
        let g2 = res_f_vt.gradient_au.as_ref().expect("verytight gradient");
        let mut max_dg = 0.0_f64;
        for (r1, r2) in g1.iter().zip(g2.iter()) {
            for q in 0..3 {
                max_dg = max_dg.max((r1[q] - r2[q]).abs());
            }
        }
        eprintln!("[SCF SPLIT water_b3lyp_force] max |dGrad|={max_dg:.2e}");
        assert!(max_dg <= 1.0e-7, "water Force |dGrad|={max_dg:.3e} > 1e-7");
    }

    #[test]
    fn scrf_guards_reject_unsupported_combinations() {
        let cases = [
            (
                "# MP2/STO-3G SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "MP2",
            ),
            (
                "# UMP2/STO-3G SCRF=(IEFPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "UMP2",
            ),
            (
                "# CCSD/STO-3G SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "CCSD",
            ),
            (
                "# CASSCF(2,2)/STO-3G SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "CASSCF",
            ),
            (
                "# CIS(NStates=2)/STO-3G SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "CIS",
            ),
            (
                "# TD(NStates=2) B3LYP/STO-3G SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "TD-DFT",
            ),
            (
                "# RHF/STO-3G SCRF=(SMD,Solvent=CCl4)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
                "SMD descriptor table",
            ),
        ];
        for (gjf, needle) in cases {
            let deck = input_parser::parse_gjf(gjf).expect("deck should parse");
            let err = ensure_scrf_supported(&deck).expect_err("should reject");
            let msg = err.to_string();
            assert!(
                msg.contains(needle),
                "expected '{needle}' in error message: {msg}"
            );
        }

        let grad_allowed_cases = [
            "# RHF/STO-3G Force SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "# RHF/STO-3G Opt SCRF=(IEFPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "# RHF/STO-3G Freq SCRF=(COSMO,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
        ];
        for gjf in grad_allowed_cases {
            let deck = input_parser::parse_gjf(gjf).expect("deck should parse");
            ensure_gradient_supported(&deck).expect("PCM numerical fallback should be allowed");
        }
        let nmr_pcm = input_parser::parse_gjf(
            "# RHF/STO-3G NMR SCRF=(CPCM,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
        )
        .expect("deck");
        ensure_scrf_supported(&nmr_pcm).expect("SCRF+NMR should be allowed");

        let grad_blocked_cases = [(
            "# RHF/STO-3G Opt SCRF=(SMD,Solvent=Water)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "SMD (experimental)",
        )];
        for (gjf, needle) in grad_blocked_cases {
            let deck = input_parser::parse_gjf(gjf).expect("deck should parse");
            let err = ensure_gradient_supported(&deck).expect_err("should reject");
            let msg = err.to_string();
            assert!(
                msg.contains(needle),
                "expected '{needle}' in error message: {msg}"
            );
        }
    }

    #[test]
    fn scrf_nmr_eps1_matches_gas_and_monotone_epsilon() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let backend = compute_backend::CpuReferenceBackend::detect();
        let geom = "O 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n";
        let run_iso = |route: &str| -> (f64, f64) {
            let gjf = format!("{route}\n\nh2o_scrf_nmr\n\n0 1\n{geom}");
            let deck = input_parser::parse_gjf(&gjf).expect("parse");
            let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("run");
            let arr = res.json_payload["nmr"]["atom_shieldings"]
                .as_array()
                .expect("atom_shieldings");
            (
                arr[0]["isotropic_ppm"].as_f64().expect("O iso"),
                arr[1]["isotropic_ppm"].as_f64().expect("H iso"),
            )
        };
        let (o_gas, h_gas) = run_iso("#P RHF/STO-3G NMR");
        let (o_e1, h_e1) = run_iso("#P RHF/STO-3G NMR SCRF=(CPCM,Eps=1.0)");
        assert!(
            (o_e1 - o_gas).abs() < 1.0e-4 && (h_e1 - h_gas).abs() < 1.0e-4,
            "eps=1 must match gas: gas=({o_gas:.6},{h_gas:.6}) vs eps1=({o_e1:.6},{h_e1:.6})"
        );
        let (o_e4, h_e4) = run_iso("#P RHF/STO-3G NMR SCRF=(CPCM,Eps=4.0)");
        let (o_e78, h_e78) = run_iso("#P RHF/STO-3G NMR SCRF=(CPCM,Eps=78.39)");
        // Monotone dependence on dielectric constant for both O and H
        assert!(
            (o_e1 <= o_e4 && o_e4 <= o_e78) || (o_e1 >= o_e4 && o_e4 >= o_e78),
            "non-monotone O shielding: {o_e1:.4}, {o_e4:.4}, {o_e78:.4}"
        );
        assert!(
            (h_e1 <= h_e4 && h_e4 <= h_e78) || (h_e1 >= h_e4 && h_e4 >= h_e78),
            "non-monotone H shielding: {h_e1:.4}, {h_e4:.4}, {h_e78:.4}"
        );
        assert!(
            (o_e78 - o_gas).abs() > 1.0e-2,
            "expected non-zero solvent shift"
        );
    }

    #[test]
    fn tms_reference_shifts_zero_and_additive() {
        let _guard = TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let tms = scf_core::tms_reference_molecule().expect("tms mol");
        assert_eq!(tms.atoms.len(), 17);
        let backend = compute_backend::CpuReferenceBackend::detect();
        let gjf_c2h6 = "#P RHF/STO-3G NMR=(GIAO,Reference=TMS)\n\nethane\n\n0 1\n\
C  0.000000  0.000000  0.765000\n\
C  0.000000  0.000000 -0.765000\n\
H  0.000000  1.019000  1.158000\n\
H  0.882480 -0.509500  1.158000\n\
H -0.882480 -0.509500  1.158000\n\
H  0.000000 -1.019000 -1.158000\n\
H -0.882480  0.509500 -1.158000\n\
H  0.882480  0.509500 -1.158000\n";
        let deck = input_parser::parse_gjf(gjf_c2h6).expect("parse ethane");
        assert_eq!(deck.nmr_reference.as_deref(), Some("TMS"));
        let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("ethane nmr");
        let nmr = &res.json_payload["nmr"];
        assert_eq!(nmr["reference"], "TMS");
        let sh = nmr["atom_shieldings"].as_array().expect("shieldings");
        let dl = nmr["shifts_ppm"].as_array().expect("shifts");
        assert_eq!(sh.len(), dl.len());
        let dc = dl[0].as_f64().expect("C shift");
        let dh = dl[2].as_f64().expect("H shift");
        assert!(dc.is_finite() && dh.is_finite());

        // Self-reference check: average shift of TMS Si, C, H == 0.000000 ppm.
        let by_sym = cached_tms_shieldings_for_deck(&deck).expect("tms cache");
        let mut fake = scf_core::NmrResult {
            gauge_origin_bohr: [0.0; 3],
            is_giao: true,
            atom_shieldings: by_sym
                .iter()
                .enumerate()
                .map(|(i, (sym, s))| scf_core::AtomShieldingTensor {
                    atom_index: i,
                    symbol: sym.clone(),
                    isotropic_ppm: *s,
                    anisotropy_ppm: 0.0,
                    diamagnetic_iso_ppm: *s,
                    paramagnetic_iso_ppm: 0.0,
                    eigenvalues_ppm: [*s; 3],
                    tensor_ppm: [*s, 0.0, 0.0, 0.0, *s, 0.0, 0.0, 0.0, *s],
                })
                .collect(),
            reference: None,
            shifts_ppm: Vec::new(),
        };
        scf_core::apply_reference_shifts(&mut fake, "TMS", &by_sym);
        for d in fake.shifts_ppm.iter().flatten() {
            assert!(d.abs() < 1.0e-12, "TMS self-shift must be 0, got {d}");
        }
    }
}
