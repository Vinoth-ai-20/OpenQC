//! Shared job execution pipeline used by both the `openqc run` CLI and `--rpc` JSON-RPC 2.0 server.

use std::cell::RefCell;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

pub mod telemetry;

use basis_sets::{BasisSet, load_builtin_basis, parse_gen_basis_and_ecp};
use compute_backend::{BackendRequest, ComputeBackend, GpuTelemetry};
use correlation_methods::{
    TddftMode, run_casscf, run_cis, run_rhf_ccsd, run_rmp2, run_tddft, run_uhf_ccsd, run_ump2,
};
use dft_core::{DftConfig, compute_d3bj, run_rks_with_ext, run_uks_with_ext};
use geometry_optimizer::{
    OptConfig, OptStepRecord, optimize_geometry, optimize_mod_redundant, optimize_ts,
    qst_initial_guess, run_coordinate_scan, run_irc,
};
use gradients::{NuclearGradient, dft_gradient, rhf_gradient, rmp2_gradient, rohf_gradient, uhf_gradient};
use input_parser::{CalculationMethod, EspChargeKind, JobKind, ParsedJobDeck};
use linear_algebra::Matrix64;
use molecular_integrals::compute_one_electron_integrals;
use molecule_model::Molecule;
use output_writer::{
    CubeGridQuality, CubeKind, EspGridKind, NativeCheckpoint, append_anharmonic_section,
    append_casscf_section, append_ccsd_section, append_cis_section, append_esp_charges_section,
    append_fchk_freq_section, append_fchk_gradient_section, append_freq_section,
    append_gradient_section, append_irc_section, append_mp2_section, append_nbo_section,
    append_nmr_section, append_opt_section, append_raman_section, append_scan_section,
    append_smd_section, append_ts_section, compute_esp_charges, format_fchk, format_fchk_dft,
    format_fchk_rohf, format_fchk_uhf, format_log, format_log_dft, format_log_rohf, format_log_uhf,
};
use quantum_types::{EngineError, ExternalPotential, Result};
use scf_core::{
    RhfResult, RohfConfig, ScfCycleRecord, UhfConfig, compute_nbo_analysis, compute_nmr_shielding,
    compute_static_polarizability, run_rhf_with_ext, run_rohf_with_ext, run_uhf_with_ext,
};
use serde_json::{Value, json};
use solvation::{PcmKind, PcmSolver, SmdSolventDescriptors, evaluate_smd_cds, smd_cds_gradient};
use vibrations::{
    FreqConfig, compute_anharmonic_vpt2, compute_frequencies, compute_raman_spectrum,
};

/// Live progress telemetry emitted during execution.
pub enum ProgressEvent<'a> {
    ScfCycle(&'a ScfCycleRecord),
    OptStep(&'a OptStepRecord),
    Stage(&'a str),
}

/// Cooperative cancellation & G09W-style pause controls (`Pause`, `Pause @Next Link`, `Kill`).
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
                return Err(EngineError::Numerical("calculation killed while paused".into()));
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        if self.cancel.load(Ordering::Relaxed) {
            return Err(EngineError::Numerical("calculation killed by user".into()));
        }
        Ok(())
    }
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
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<ExecutedJob> {
    if steps.is_empty() || start_step >= steps.len() {
        return Err(EngineError::InvalidGeometry(
            "invalid --Link1-- step index or empty step list".into(),
        ));
    }
    let cancel_flag = ctrl.map(|c| &c.cancel);
    let exec_t0 = std::time::Instant::now();
    let (tel_tx, tel_rx) = std::sync::mpsc::channel();
    let backend_label = format!("{:?}", backend.capabilities().backend);
    let requested_nproc = steps[start_step]
        .link0
        .nproc_shared
        .and_then(|n| u32::try_from(n).ok());
    let tel_handle = telemetry::spawn_job_telemetry_sampler(
        1,
        steps[start_step].title.clone(),
        "OpenQC".to_string(),
        backend_label,
        Some(std::process::id()),
        requested_nproc,
        tel_tx,
    );

    let mut combined_log = String::new();
    let mut last_job: Option<ExecutedJob> = None;

    let step_result: Result<()> = (|| {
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

            let mut step_deck = raw_step.clone();
            if rel_idx > start_step
                && step_deck.geom_from_checkpoint
                && let Some(prev) = &last_job
            {
                step_deck.molecule = prev.final_molecule.clone();
            }

            let job = execute_deck_with_control(&step_deck, backend, ctrl, cancel_flag, on_progress)?;
            if !combined_log.is_empty() {
                combined_log.push_str("\n------------------------------------------------------------\n");
                combined_log.push_str(&format!("--Link1-- Step {}/{}\n", rel_idx + 1, steps.len()));
            }
            combined_log.push_str(&job.log_text);
            last_job = Some(job);
        }
        Ok(())
    })();

    let status_label = match &step_result {
        Ok(()) => "Completed".to_string(),
        Err(_) if cancel_flag.is_some_and(|f| f.load(Ordering::Relaxed)) => "Cancelled".to_string(),
        Err(_) => "Failed".to_string(),
    };
    tel_handle.stop_flag.store(true, Ordering::Relaxed);
    let _ = tel_handle.finish_tx.send(telemetry::TelemetryFinalize {
        status_label,
        wall_secs: exec_t0.elapsed().as_secs_f64(),
        pid: Some(std::process::id()),
    });
    let completed_telemetry = tel_rx.recv_timeout(Duration::from_secs(5)).ok();

    step_result?;

    let mut final_job = last_job.ok_or_else(|| EngineError::Numerical("no steps executed".into()))?;
    if let Some(tel) = completed_telemetry {
        if !combined_log.ends_with('\n') {
            combined_log.push('\n');
        }
        for line in &tel.lines {
            combined_log.push_str(line);
            combined_log.push('\n');
        }
        final_job.telemetry_lines = tel.lines;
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
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<ExecutedJob> {
    execute_deck_with_control(deck, backend, None, cancel, on_progress)
}

fn execute_deck_with_control(
    deck: &ParsedJobDeck,
    backend: &dyn ComputeBackend,
    ctrl: Option<&ExecutionControl>,
    cancel: Option<&AtomicBool>,
    on_progress: &mut dyn FnMut(ProgressEvent<'_>),
) -> Result<ExecutedJob> {
    let wait_ctrl = |boundary: bool| -> Result<()> {
        if let Some(c) = ctrl {
            c.wait_if_paused(boundary)?;
        } else if cancel.is_some_and(|f| f.load(Ordering::Relaxed)) {
            return Err(EngineError::Numerical("calculation cancelled by caller".into()));
        }
        Ok(())
    };
    wait_ctrl(true)?;

    match deck.job_kind {
        JobKind::SinglePoint | JobKind::Force => {
            let need_grad = matches!(deck.job_kind, JobKind::Force);
            let mut eval = evaluate_single_point(&deck.molecule, deck, backend, need_grad, cancel, ctrl, on_progress)?;
            let mut log_text = eval.log_text;
            let grad_vecs = eval.gradient.as_ref().map(|g| g.gradient_ha_per_bohr.clone());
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
            })
        }
        JobKind::Opt { tight } => {
            ensure_gradient_supported(deck)?;
            let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
            let cb = RefCell::new(on_progress);
            let eval_fn = |mol: &Molecule| {
                wait_ctrl(false)?;
                let mut guard = cb.borrow_mut();
                let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *guard)?;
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
            let mut final_eval = evaluate_single_point(
                &opt.final_molecule,
                deck,
                backend,
                true,
                cancel,
                ctrl,
                *cb.borrow_mut(),
            )?;
            if let Some(ref mut chk) = final_eval.checkpoint {
                chk.opt_steps = opt.steps.clone();
            }
            let mut log_text = final_eval.log_text;
            let grad_vecs = final_eval.gradient.as_ref().map(|g| g.gradient_ha_per_bohr.clone());
            if let Some(g) = &final_eval.gradient {
                append_gradient_section(&mut log_text, &opt.final_molecule, g);
                if let Some(ref mut ft) = final_eval.fchk_text {
                    append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                }
            }
            append_opt_section(&mut log_text, &opt);
            let payload = json!({
                "job": "Opt",
                "converged": opt.converged,
                "final_energy_ha": opt.final_energy_ha,
                "steps": opt.steps,
                "final_gradient": opt.final_gradient,
                "final_molecule": opt.final_molecule,
            });
            let summary_line = format!(
                "Normal termination of OpenQC: Opt {} ({} steps, E={:.12} Eh)",
                if opt.converged { "converged" } else { "stopped" },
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
            })
        }
        JobKind::Freq { symmetry_number } => {
            ensure_gradient_supported(deck)?;
            let mut eval0 =
                evaluate_single_point(&deck.molecule, deck, backend, true, cancel, ctrl, on_progress)?;
            let fcfg = FreqConfig {
                symmetry_number,
                ..Default::default()
            };
            let cb = RefCell::new(on_progress);
            let freq = compute_frequencies(&deck.molecule, eval0.energy_ha, &fcfg, |mol| {
                wait_ctrl(false)?;
                let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *cb.borrow_mut())?;
                let g = ev.gradient.ok_or_else(|| {
                    EngineError::Numerical("missing analytical gradient in Freq".into())
                })?;
                Ok((g, ev.dipole_au))
            })?;
            if let Some(ref mut chk) = eval0.checkpoint {
                chk.frequency_result = Some(freq.clone());
            }
            let mut log_text = eval0.log_text;
            let grad_vecs = eval0.gradient.as_ref().map(|g| g.gradient_ha_per_bohr.clone());
            if let Some(g) = &eval0.gradient {
                append_gradient_section(&mut log_text, &deck.molecule, g);
                if let Some(ref mut ft) = eval0.fchk_text {
                    append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                }
            }
            append_freq_section(&mut log_text, &deck.molecule, &freq);
            if let Some(ref mut ft) = eval0.fchk_text {
                append_fchk_freq_section(ft, &deck.molecule, &freq);
            }
            let mut payload = serde_json::to_value(&freq).map_err(|e| EngineError::Io(e.to_string()))?;
            if deck.raman {
                let ram = compute_raman_spectrum(&deck.molecule, &freq, 0.005, |mol| {
                    wait_ctrl(false)?;
                    eval_static_polarizability_for_deck(mol, deck, backend, cancel, ctrl, *cb.borrow_mut())
                })?;
                append_raman_section(&mut log_text, &ram);
                payload["raman"] = serde_json::to_value(&ram).map_err(|e| EngineError::Io(e.to_string()))?;
            }
            if deck.anharmonic {
                let anh = compute_anharmonic_vpt2(&deck.molecule, &freq, |mol| {
                    wait_ctrl(false)?;
                    let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *cb.borrow_mut())?;
                    ev.gradient.ok_or_else(|| EngineError::Numerical("missing grad in VPT2".into()))
                })?;
                append_anharmonic_section(&mut log_text, &anh);
                payload["anharmonic"] = serde_json::to_value(&anh).map_err(|e| EngineError::Io(e.to_string()))?;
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
            })
        }
        JobKind::OptFreq {
            tight,
            symmetry_number,
        } => {
            ensure_gradient_supported(deck)?;
            let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
            let cb = RefCell::new(on_progress);
            let opt = optimize_geometry(
                &deck.molecule,
                &opt_cfg,
                |mol| {
                    wait_ctrl(false)?;
                    let mut guard = cb.borrow_mut();
                    let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *guard)?;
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
            let mut final_eval = evaluate_single_point(
                &opt.final_molecule,
                deck,
                backend,
                true,
                cancel,
                ctrl,
                *cb.borrow_mut(),
            )?;
            let fcfg = FreqConfig {
                symmetry_number,
                ..Default::default()
            };
            let freq = compute_frequencies(
                &opt.final_molecule,
                final_eval.energy_ha,
                &fcfg,
                |mol| {
                    wait_ctrl(false)?;
                    let mut guard = cb.borrow_mut();
                    let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *guard)?;
                    let g = ev.gradient.ok_or_else(|| {
                        EngineError::Numerical("missing analytical gradient in Freq".into())
                    })?;
                    Ok((g, ev.dipole_au))
                },
            )?;
            if let Some(ref mut chk) = final_eval.checkpoint {
                chk.opt_steps = opt.steps.clone();
                chk.frequency_result = Some(freq.clone());
            }
            let mut log_text = final_eval.log_text;
            let grad_vecs = final_eval.gradient.as_ref().map(|g| g.gradient_ha_per_bohr.clone());
            if let Some(g) = &final_eval.gradient {
                append_gradient_section(&mut log_text, &opt.final_molecule, g);
                if let Some(ref mut ft) = final_eval.fchk_text {
                    append_fchk_gradient_section(ft, &g.gradient_ha_per_bohr);
                }
            }
            append_opt_section(&mut log_text, &opt);
            append_freq_section(&mut log_text, &opt.final_molecule, &freq);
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
            })
        }
        JobKind::TsOpt { tight, qst2, qst3 } => {
            ensure_gradient_supported(deck)?;
            let opt_cfg = OptConfig::from_preset(tight).with_algorithm(deck.opt_algorithm);
            let cb = RefCell::new(on_progress);
            let mut eval_fn = |mol: &Molecule| {
                wait_ctrl(false)?;
                let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *cb.borrow_mut())?;
                let g = ev.gradient.ok_or_else(|| EngineError::Numerical("missing grad in Opt=TS".into()))?;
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
            let ts = optimize_ts(
                &ts_init,
                &opt_cfg,
                tangent.as_deref(),
                eval_fn,
                |step| {
                    let _ = wait_ctrl(true);
                    (*cb.borrow_mut())(ProgressEvent::OptStep(step));
                },
            )?;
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
            let grad_vecs = final_eval.gradient.as_ref().map(|g| g.gradient_ha_per_bohr.clone());
            append_ts_section(&mut log_text, &ts);
            let payload = serde_json::to_value(&ts).map_err(|e| EngineError::Io(e.to_string()))?;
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
            })
        }
        JobKind::Scan { mode } => {
            ensure_gradient_supported(deck)?;
            let opt_cfg = OptConfig::default().with_algorithm(deck.opt_algorithm);
            let cb = RefCell::new(on_progress);
            let scan = run_coordinate_scan(&deck.molecule, &deck.mod_redundant, mode, &opt_cfg, |mol| {
                wait_ctrl(false)?;
                let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *cb.borrow_mut())?;
                let g = ev.gradient.ok_or_else(|| EngineError::Numerical("missing grad in Scan".into()))?;
                Ok((ev.energy_ha, g))
            })?;
            let last_mol = scan
                .points
                .last()
                .map(|p| molecule_with_coords_slice(&deck.molecule, &p.coords_bohr))
                .transpose()?
                .unwrap_or_else(|| deck.molecule.clone());
            let mut final_eval = evaluate_single_point(
                &last_mol,
                deck,
                backend,
                false,
                cancel,
                ctrl,
                *cb.borrow_mut(),
            )?;
            let mut log_text = final_eval.log_text;
            append_scan_section(&mut log_text, &scan);
            final_eval.json_payload["scan"] =
                serde_json::to_value(&scan).map_err(|e| EngineError::Io(e.to_string()))?;
            let summary_line = format!(
                "Normal termination of OpenQC: Scan ({} points)",
                scan.points.len()
            );
            Ok(ExecutedJob {
                total_energy_ha: scan.points.last().map_or(final_eval.energy_ha, |p| p.energy_ha),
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
            let irc = run_irc(&deck.molecule, direction, max_points, step_bohr, |mol| {
                wait_ctrl(false)?;
                let ev = evaluate_single_point(mol, deck, backend, true, cancel, ctrl, *cb.borrow_mut())?;
                let g = ev.gradient.ok_or_else(|| EngineError::Numerical("missing grad in IRC".into()))?;
                Ok((ev.energy_ha, g))
            })?;
            let last_mol = irc
                .points
                .last()
                .map(|p| molecule_with_coords_slice(&deck.molecule, &p.coords_bohr))
                .transpose()?
                .unwrap_or_else(|| deck.molecule.clone());
            let mut final_eval = evaluate_single_point(
                &last_mol,
                deck,
                backend,
                false,
                cancel,
                ctrl,
                *cb.borrow_mut(),
            )?;
            let mut log_text = final_eval.log_text;
            append_irc_section(&mut log_text, &irc);
            final_eval.json_payload["irc"] =
                serde_json::to_value(&irc).map_err(|e| EngineError::Io(e.to_string()))?;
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
            })
        }
    }
}

pub fn write_executed_artifacts(
    log_path: &Path,
    fchk_path: Option<&Path>,
    ochk_path: Option<&Path>,
    job: &ExecutedJob,
) -> Result<()> {
    fs::write(log_path, &job.log_text)
        .map_err(|e| EngineError::Io(format!("failed to write {}: {e}", log_path.display())))?;
    if let (Some(fp), Some(ft)) = (fchk_path, &job.fchk_text) {
        fs::write(fp, ft)
            .map_err(|e| EngineError::Io(format!("failed to write {}: {e}", fp.display())))?;
    }
    if let (Some(op), Some(chk)) = (ochk_path, &job.checkpoint) {
        chk.save_to_file(op)?;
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
}

fn ensure_gradient_supported(deck: &ParsedJobDeck) -> Result<()> {
    if let Some(ref pcm) = deck.pcm
        && pcm.kind != PcmKind::Smd
    {
        return Err(EngineError::UnsupportedFeature(
            "analytical C-PCM/IEF-PCM solvation nuclear gradients are not supported yet; use SCRF=SMD or SinglePoint".into(),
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
        let block = deck.custom_basis_section.as_deref().ok_or_else(|| {
            EngineError::InvalidBasisSet {
                basis: deck.basis_name.clone(),
                reason: "Gen/GenECP requires custom basis/ECP section after coordinates".into(),
            }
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
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
            };
            let dft = run_rks_with_ext(&mol_eff, &basis, backend, &dft_cfg, None, cancel, |c| {
                on_progress(ProgressEvent::ScfCycle(c))
            })?;
            dft_to_rhf_shim(&dft)
        }
        _ => run_rhf_with_ext(&mol_eff, &basis, backend, &deck.scf_config, None, cancel, |c| {
            if let Some(ctr) = ctrl {
                let _ = ctr.wait_if_paused(false);
            }
            on_progress(ProgressEvent::ScfCycle(c))
        })?,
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
    need_grad: bool,
    gradient: &mut Option<NuclearGradient>,
    energy_ha: &mut f64,
    log_text: &mut String,
    json_payload: &mut Value,
) -> Result<()> {
    if let Some(ref pcm) = deck.pcm
        && pcm.kind == PcmKind::Smd
    {
        let desc = SmdSolventDescriptors::from_name(&pcm.solvent_name).unwrap_or_else(|| {
            let mut w = SmdSolventDescriptors::water();
            w.dielectric_eps = pcm.dielectric_eps;
            w
        });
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
        if let Some(rhf) = rhf_for_nmr {
            let nmr = compute_nmr_shielding(mol_eff, basis, rhf)?;
            append_nmr_section(log_text, &nmr);
            json_payload["nmr"] =
                serde_json::to_value(&nmr).map_err(|e| EngineError::Io(e.to_string()))?;
        } else {
            return Err(EngineError::UnsupportedFeature(
                "NMR shielding requires a closed-shell RHF or RKS reference wavefunction".into(),
            ));
        }
    }

    Ok(())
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
    if let Some(c) = ctrl {
        c.wait_if_paused(false)?;
    }
    let basis = load_deck_basis(deck, molecule)?;
    let mol_eff = molecule_with_ecps(&basis, molecule)?;
    let basis_name = basis.name.clone();
    let deck_mol = deck_with_molecule(deck, &mol_eff);
    let pcm_solver = build_pcm_solver(&mol_eff, &basis, deck)?;
    let ext_pot: Option<&dyn ExternalPotential> =
        pcm_solver.as_ref().map(|p| p as &dyn ExternalPotential);

    match deck.method {
        CalculationMethod::Rhf => {
            let rhf = run_rhf_with_ext(
                &mol_eff,
                &basis,
                backend,
                &deck.scf_config,
                ext_pot,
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
                Some(rhf_gradient(&mol_eff, &basis, &rhf, deck.scf_config.eri_threshold)?)
            } else {
                None
            };
            let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
            let fchk_text = Some(format_fchk(&deck.title, &basis_name, &mol_eff, &basis, &rhf));
            let mut json_payload =
                serde_json::to_value(&rhf).map_err(|e| EngineError::Io(e.to_string()))?;
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &rhf.density_matrix,
                None,
                Some(&rhf),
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
                summary_label: format!("E(RHF), {n_cycles} cycles"),
                n_cycles,
            })
        }
        CalculationMethod::Uhf => {
            let uhf_cfg = UhfConfig {
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                mix_homo_lumo: deck.mix_homo_lumo,
                adaptive_stabilization: deck.scf_config.adaptive_stabilization,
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
            let fchk_text = Some(format_fchk_uhf(&deck.title, &basis_name, &mol_eff, &basis, &uhf));
            let mut json_payload =
                serde_json::to_value(&uhf).map_err(|e| EngineError::Io(e.to_string()))?;
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &p_tot,
                Some((&uhf.alpha_density_matrix, &uhf.beta_density_matrix)),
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
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
            };
            let rohf =
                run_rohf_with_ext(&mol_eff, &basis, backend, &rohf_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mut energy_ha = rohf.total_energy_ha;
            let mut gradient = if need_grad {
                Some(rohf_gradient(&mol_eff, &basis, &rohf, rohf_cfg.eri_threshold)?)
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
            let fchk_text = Some(format_fchk_rohf(&deck.title, &basis_name, &mol_eff, &basis, &rohf));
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
            })
        }
        CalculationMethod::Dft {
            functional,
            unrestricted,
        } => {
            let dft_cfg = DftConfig {
                functional,
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
            };
            let mut dft = if unrestricted {
                run_uks_with_ext(&mol_eff, &basis, backend, &dft_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?
            } else {
                run_rks_with_ext(&mol_eff, &basis, backend, &dft_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?
            };
            let d3 = if deck.empirical_dispersion_d3bj {
                Some(compute_d3bj(&mol_eff, functional)?)
            } else {
                None
            };
            if let Some(ref d3_res) = d3 {
                dft.total_energy_ha += d3_res.energy_ha;
            }
            let mut energy_ha = dft.total_energy_ha;
            let mut gradient = if need_grad {
                let mut g =
                    dft_gradient(&mol_eff, &basis, &dft, dft_cfg.grid, dft_cfg.eri_threshold)?;
                if let Some(ref d3_res) = d3 {
                    let mut combined = g.gradient_ha_per_bohr;
                    for (a, ga) in combined.iter_mut().enumerate() {
                        ga[0] += d3_res.gradient_ha_per_bohr[a][0];
                        ga[1] += d3_res.gradient_ha_per_bohr[a][1];
                        ga[2] += d3_res.gradient_ha_per_bohr[a][2];
                    }
                    g = NuclearGradient::from_atom_grads(combined);
                }
                Some(g)
            } else {
                None
            };
            let rhf_equiv = if !unrestricted {
                Some(dft_to_rhf_shim(&dft))
            } else {
                None
            };
            let mut log_text = format_log_dft(&deck_mol, &basis, backend.capabilities(), &dft);
            let fchk_text = Some(format_fchk_dft(&deck.title, &basis_name, &mol_eff, &basis, &dft));
            let mut json_payload =
                serde_json::to_value(&dft).map_err(|e| EngineError::Io(e.to_string()))?;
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
            if let Some(d3_res) = &d3 {
                json_payload["d3bj"] =
                    serde_json::to_value(d3_res).map_err(|e| EngineError::Io(e.to_string()))?;
            }
            if let Some(p) = &pcm_solver {
                json_payload["pcm"] = json!({
                    "kind": format!("{:?}", p.config.kind),
                    "solvent": p.config.solvent_name,
                    "eps": p.config.dielectric_eps,
                    "n_tesserae": p.n_tesserae,
                });
            }
            let n_cycles = dft.cycles.len();
            let checkpoint = Some(NativeCheckpoint::from_dft(
                &deck.title,
                &deck.route_line,
                &basis_name,
                mol_eff,
                basis,
                &dft,
            ));
            Ok(SinglePointEval {
                energy_ha,
                dipole_au: dft.dipole_au,
                gradient,
                log_text,
                fchk_text,
                checkpoint,
                json_payload,
                summary_label: format!("E({}), {n_cycles} cycles", dft.functional.name()),
                n_cycles,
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
            let mp2 = run_rmp2(&basis, &rhf)?;
            let mut energy_ha = mp2.total_energy_ha;
            let mut gradient = if need_grad {
                Some(rmp2_gradient(&mol_eff, &basis, &rhf, deck.scf_config.eri_threshold)?)
            } else {
                None
            };
            let mut log_text = format_log(&deck_mol, &basis, backend.capabilities(), &rhf);
            append_mp2_section(&mut log_text, &mp2);
            let fchk_text = Some(format_fchk(&deck.title, &basis_name, &mol_eff, &basis, &rhf));
            let mut json_payload = json!({
                "rhf": rhf,
                "mp2": mp2,
                "total_energy_ha": energy_ha,
            });
            apply_post_scf_properties(
                &mol_eff,
                &basis,
                deck,
                &rhf.density_matrix,
                None,
                Some(&rhf),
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
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
                mix_homo_lumo: deck.mix_homo_lumo,
                adaptive_stabilization: deck.scf_config.adaptive_stabilization,
            };
            let uhf =
                run_uhf_with_ext(&mol_eff, &basis, backend, &uhf_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mp2 = run_ump2(&basis, &uhf)?;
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
            let fchk_text = Some(format_fchk_uhf(&deck.title, &basis_name, &mol_eff, &basis, &uhf));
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
                    eri_threshold: deck.scf_config.eri_threshold,
                    overlap_threshold: deck.scf_config.overlap_threshold,
                    diis_subspace: deck.scf_config.diis_subspace,
                    guess: deck.scf_config.guess,
                    mix_homo_lumo: deck.mix_homo_lumo,
                    adaptive_stabilization: deck.scf_config.adaptive_stabilization,
                };
                let uhf =
                    run_uhf_with_ext(&mol_eff, &basis, backend, &uhf_cfg, ext_pot, cancel, |c| {
                        on_progress(ProgressEvent::ScfCycle(c))
                    })?;
                let cc = run_uhf_ccsd(&basis, &uhf, triples, 100, 1.0e-8)?;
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
                let cc = run_rhf_ccsd(&basis, &rhf, triples, 100, 1.0e-8)?;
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
            let fchk_text = Some(format_fchk(&deck.title, &basis_name, &mol_eff, &basis, &rhf));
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
                grid: deck.dft_grid,
                max_cycles: deck.scf_config.max_cycles,
                energy_tol: deck.scf_config.energy_tol,
                density_rms_tol: deck.scf_config.density_rms_tol,
                eri_threshold: deck.scf_config.eri_threshold,
                overlap_threshold: deck.scf_config.overlap_threshold,
                diis_subspace: deck.scf_config.diis_subspace,
                guess: deck.scf_config.guess,
            };
            let rks =
                run_rks_with_ext(&mol_eff, &basis, backend, &dft_cfg, ext_pot, cancel, |c| {
                    on_progress(ProgressEvent::ScfCycle(c))
                })?;
            let mode = if tda { TddftMode::Tda } else { TddftMode::FullRpa };
            let td = run_tddft(&mol_eff, &basis, backend, &rks, dft_cfg.grid, mode, n_states)?;
            let mut log_text = format_log_dft(&deck_mol, &basis, backend.capabilities(), &rks);
            append_cis_section(&mut log_text, &td);
            let fchk_text = Some(format_fchk_dft(&deck.title, &basis_name, &mol_eff, &basis, &rks));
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
        let one_based: usize = n_str.parse().map_err(|_| {
            EngineError::InvalidGeometry(format!("invalid MO index '{n_str}'"))
        })?;
        if one_based == 0 {
            return Err(EngineError::InvalidGeometry("MO index is 1-based (>= 1)".into()));
        }
        Ok(CubeKind::MolecularOrbital(one_based - 1))
    } else {
        Err(EngineError::UnsupportedFeature(format!(
            "unsupported cube kind '{s}' (expected density, spin, homo, lumo, mo=N)"
        )))
    }
}
