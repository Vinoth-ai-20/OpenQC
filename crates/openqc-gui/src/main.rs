//! OpenQC-RS Desktop Control Center (`openqc-gui`):
//! Complete G09W-workflow quantum chemistry workbench with modern UI styling,
//! mandatory GPU execution, brief hover tooltips with tutorial links, multi-step
//! `--Link1--` job entry, Pause/Resume controls, G09W utilities, 3D result graphs,
//! and ML-assisted optimization (`Opt=ML`).

mod help_catalog;
mod presets;
mod utilities;
mod viz_3d;

use std::fs;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::Ordering;
use std::sync::mpsc::{self, Receiver};
use std::thread;
use std::time::Instant;

use basis_sets::{load_builtin_basis, parse_gen_basis_and_ecp};
use compute_backend::{
    BackendKind, ComputeBackend, CpuReferenceBackend, CudaComputeBackend, DeviceCapabilities,
    GpuTelemetry, create_compute_backend, discover_all_capabilities, probe_cuda_devices,
};
use eframe::egui::{self, Color32, RichText};
use egui_plot::{Line, Plot, PlotPoints};
use help_catalog::{HelpSystemState, HelpTopic};
use input_parser::parse_multi_step_gjf;
use job_runner::{
    ExecutedJob, ExecutionControl, ProgressEvent, execute_multi_step_deck, parse_backend_request,
    write_executed_artifacts,
};
use linear_algebra::Matrix64;
use output_writer::{
    CubeGridQuality, CubeKind, NativeCheckpoint, evaluate_cube_data_with_spin,
};
use presets::{
    JobStepForm, RouteBuilderState, SAMPLE_DECKS, reassemble_gjf_sections, split_gjf_sections,
};
use utilities::{PreferencesState, UtilitiesState, UtilityAction, UtilityTab};
use viz_3d::{ActiveResultsSnapshot, Viz3dState, VizMode};

fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("OpenQC-RS Control Center (GPU Quantum Chemistry Workbench)")
            .with_inner_size([1360.0, 860.0])
            .with_min_inner_size([1024.0, 660.0]),
        ..Default::default()
    };
    eframe::run_native(
        "OpenQC-RS",
        options,
        Box::new(|_cc| Ok(Box::new(OpenQcGuiApp::new()))),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EditorViewMode {
    StructuredG09W,
    RawRouteBuilder,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RightTab {
    OutputLog,
    Results3D,
    ConvergencePlot,
    BatchQueue,
    ExportsAndCubes,
    HardwareBackends,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BatchStatus {
    Pending,
    Running,
    Completed,
    Failed,
    Cancelled,
}

#[derive(Debug, Clone)]
struct BatchJobEntry {
    id: u64,
    stem: String,
    gjf_text: String,
    work_dir: PathBuf,
    backend: String,
    start_step: usize,
    status: BatchStatus,
    elapsed_secs: f64,
    energy_ha: Option<f64>,
    summary: String,
    log_text: String,
    log_path: Option<PathBuf>,
    fchk_path: Option<PathBuf>,
    ochk_path: Option<PathBuf>,
}

type WorkerJobOutcome = (ExecutedJob, PathBuf, Option<PathBuf>, Option<PathBuf>);

enum WorkerMessage {
    StreamLine {
        line: String,
        scf_energy_ha: Option<f64>,
        rms_dp: Option<f64>,
        stage: Option<String>,
    },
    Finished {
        job_id: u64,
        elapsed_secs: f64,
        result: Box<Result<WorkerJobOutcome, String>>,
    },
}

struct OpenQcGuiApp {
    job_stem: String,
    work_dir: String,
    gjf_text: String,
    editor_mode: EditorViewMode,
    step_forms: Vec<JobStepForm>,
    active_step_idx: usize,
    start_step_one_based: usize,
    batch_start_index: usize,
    route_builder: RouteBuilderState,

    selected_backend: &'static str,
    capabilities: Vec<DeviceCapabilities>,
    prewarm_status: String,
    prewarm_rx: Option<Receiver<String>>,
    last_gpu_telemetry: Option<GpuTelemetry>,

    right_tab: RightTab,
    live_output_lines: Vec<String>,
    full_log_text: String,
    search_query: String,
    scf_trace: Vec<f64>,
    scf_rms_trace: Vec<f64>,
    stage_banner: String,
    status_banner: String,

    next_job_id: u64,
    batch_queue: Vec<BatchJobEntry>,
    batch_running: bool,
    active_job_id: Option<u64>,
    active_started_at: Option<Instant>,
    active_ctrl: Option<Arc<ExecutionControl>>,
    worker_rx: Option<Receiver<WorkerMessage>>,
    is_paused_ui: bool,

    selected_checkpoint_path: Option<PathBuf>,
    selected_fchk_path: Option<PathBuf>,
    selected_log_path: Option<PathBuf>,
    cube_kind_idx: usize,
    cube_mo_index: usize,
    cube_grid: CubeGridQuality,
    cube_status: String,
    benchmark_report: Vec<String>,

    results_snapshot: ActiveResultsSnapshot,
    viz_3d: Viz3dState,
    preferences: PreferencesState,
    utilities: UtilitiesState,
    help: HelpSystemState,
    about_open: bool,
}

impl OpenQcGuiApp {
    fn new() -> Self {
        let capabilities = discover_all_capabilities();
        let has_cuda = capabilities
            .iter()
            .any(|c| c.backend == BackendKind::Cuda && c.supports_fp64);
        let prefs = PreferencesState::with_host_defaults(has_cuda);
        let starter = SAMPLE_DECKS[0];
        let step_forms = split_gjf_sections(starter.gjf);
        let selected_backend = if has_cuda { "cuda-required" } else { "cpu" };

        let (prewarm_status, prewarm_rx) = if has_cuda && prefs.auto_prewarm_gpu {
            let (tx, rx) = mpsc::channel();
            let ord = prefs.cuda_ordinal;
            thread::spawn(move || {
                let msg = match CudaComputeBackend::new(ord) {
                    Ok(c) => format!("CUDA Ready: {}", c.capabilities().device_name),
                    Err(e) => format!("CUDA Prewarm Warning: {e}"),
                };
                let _ = tx.send(msg);
            });
            ("Pre-warming CUDA FP64 PTX...".into(), Some(rx))
        } else if has_cuda {
            ("CUDA FP64 Detected (lazy init)".into(), None)
        } else {
            ("No CUDA FP64 device detected (CPU Reference active)".into(), None)
        };

        Self {
            job_stem: starter.stem.to_string(),
            work_dir: prefs.output_path.clone(),
            gjf_text: starter.gjf.to_string(),
            editor_mode: EditorViewMode::StructuredG09W,
            step_forms,
            active_step_idx: 0,
            start_step_one_based: 1,
            batch_start_index: 0,
            route_builder: RouteBuilderState::default(),
            selected_backend,
            capabilities,
            prewarm_status,
            prewarm_rx,
            last_gpu_telemetry: None,
            right_tab: RightTab::OutputLog,
            live_output_lines: vec![
                "OpenQC-RS Control Center Ready (G09W Workflow + GPU FP64 + 3D + ML-Opt).".into(),
                "Hover any control for a brief tip + 'More details & tutorial' link (press F1 anytime).".into(),
            ],
            full_log_text: String::new(),
            search_query: String::new(),
            scf_trace: Vec::new(),
            scf_rms_trace: Vec::new(),
            stage_banner: "Idle".into(),
            status_banner: "Ready".into(),
            next_job_id: 1,
            batch_queue: Vec::new(),
            batch_running: false,
            active_job_id: None,
            active_started_at: None,
            active_ctrl: None,
            worker_rx: None,
            is_paused_ui: false,
            selected_checkpoint_path: None,
            selected_fchk_path: None,
            selected_log_path: None,
            cube_kind_idx: 2,
            cube_mo_index: 1,
            cube_grid: CubeGridQuality::Coarse,
            cube_status: String::new(),
            benchmark_report: Vec::new(),
            results_snapshot: ActiveResultsSnapshot::default(),
            viz_3d: Viz3dState::default(),
            preferences: prefs,
            utilities: UtilitiesState::default(),
            help: HelpSystemState::default(),
            about_open: false,
        }
    }

    fn sync_gjf_from_step_forms(&mut self) {
        self.gjf_text = reassemble_gjf_sections(&self.step_forms);
    }

    fn sync_step_forms_from_gjf(&mut self) {
        self.step_forms = split_gjf_sections(&self.gjf_text);
        if self.active_step_idx >= self.step_forms.len() {
            self.active_step_idx = self.step_forms.len().saturating_sub(1);
        }
        if self.start_step_one_based > self.step_forms.len() {
            self.start_step_one_based = 1;
        }
    }

    fn load_sample_deck(&mut self, stem: &str, gjf: &str) {
        self.job_stem = stem.to_string();
        self.gjf_text = gjf.to_string();
        self.sync_step_forms_from_gjf();
        self.start_step_one_based = 1;
        self.status_banner = format!("Loaded deck: {stem}");
    }

    fn validate_current_deck(&self) -> Result<(usize, String), String> {
        let steps = parse_multi_step_gjf(&self.gjf_text).map_err(|e| e.to_string())?;
        let mut total_basis = 0usize;
        let first = &steps[0];
        let basis = {
            let low = first.basis_name.trim().to_ascii_lowercase();
            if low == "gen" || low == "genecp" || low == "gen_ecp" {
                let block = first
                    .custom_basis_section
                    .as_deref()
                    .ok_or_else(|| "Gen/GenECP requires custom basis section after coordinates".to_string())?;
                parse_gen_basis_and_ecp(block, &first.molecule, first.basis_convention, low != "gen")
                    .map_err(|e| e.to_string())?
            } else {
                load_builtin_basis(&first.basis_name, &first.molecule, first.basis_convention)
                    .map_err(|e| e.to_string())?
            }
        };
        total_basis = total_basis.max(basis.n_basis());
        let method_lbl = match first.method {
            input_parser::CalculationMethod::Rhf => "RHF",
            input_parser::CalculationMethod::Uhf => "UHF",
            input_parser::CalculationMethod::Rohf => "ROHF",
            input_parser::CalculationMethod::Mp2 => "MP2",
            input_parser::CalculationMethod::Ump2 => "UMP2",
            input_parser::CalculationMethod::Ccsd { triples: false, .. } => "CCSD",
            input_parser::CalculationMethod::Ccsd { triples: true, .. } => "CCSD(T)",
            input_parser::CalculationMethod::Casscf { .. } => "CASSCF",
            input_parser::CalculationMethod::Cis { .. } => "CIS",
            input_parser::CalculationMethod::Dft { functional, unrestricted } => {
                if unrestricted { "UKS-DFT" } else { functional.name() }
            }
            input_parser::CalculationMethod::Tddft { tda, .. } => {
                if tda { "TD-DFT (TDA)" } else { "TD-DFT (RPA)" }
            }
        };
        let ml_tag = if first.opt_algorithm == geometry_optimizer::OptAlgorithm::MlKrigingBfgs {
            " | Opt=ML"
        } else {
            ""
        };
        Ok((
            total_basis,
            format!(
                "{method_lbl}/{} ({} AOs, {} atoms, {} --Link1-- step{}{ml_tag})",
                basis.name,
                basis.n_basis(),
                first.molecule.atoms.len(),
                steps.len(),
                if steps.len() == 1 { "" } else { "s" }
            ),
        ))
    }

    fn effective_backend_name(&self) -> &'static str {
        if self.preferences.gpu_mandatory {
            "cuda-required"
        } else {
            self.selected_backend
        }
    }

    fn enqueue_current_job(&mut self, start_immediately: bool) {
        let stem = if self.job_stem.trim().is_empty() {
            format!("openqc_job_{}", self.next_job_id)
        } else {
            self.job_stem.trim().to_string()
        };
        let id = self.next_job_id;
        self.next_job_id += 1;

        self.batch_queue.push(BatchJobEntry {
            id,
            stem,
            gjf_text: self.gjf_text.clone(),
            work_dir: PathBuf::from(self.work_dir.trim()),
            backend: self.effective_backend_name().to_string(),
            start_step: self.start_step_one_based.saturating_sub(1),
            status: BatchStatus::Pending,
            elapsed_secs: 0.0,
            energy_ha: None,
            summary: "Queued".into(),
            log_text: String::new(),
            log_path: None,
            fchk_path: None,
            ochk_path: None,
        });

        if start_immediately {
            if self.active_job_id.is_none() {
                self.start_job_by_id(id);
            } else {
                self.batch_running = true;
                self.status_banner = format!("Job #{id} queued (will start next)");
            }
        } else {
            self.right_tab = RightTab::BatchQueue;
            self.status_banner = format!("Added Job #{id} to Batch Queue");
        }
    }

    fn start_next_pending_batch_job(&mut self) {
        if self.active_job_id.is_some() {
            return;
        }
        let start = self.batch_start_index.min(self.batch_queue.len());
        let next_id = self
            .batch_queue
            .iter()
            .skip(start)
            .chain(self.batch_queue.iter().take(start))
            .find(|j| j.status == BatchStatus::Pending)
            .map(|j| j.id);
        if let Some(id) = next_id {
            self.start_job_by_id(id);
        } else {
            self.batch_running = false;
        }
    }

    fn start_job_by_id(&mut self, id: u64) {
        let Some(idx) = self.batch_queue.iter().position(|j| j.id == id) else {
            return;
        };
        self.batch_queue[idx].status = BatchStatus::Running;
        self.batch_queue[idx].summary = "Running...".into();
        let stem = self.batch_queue[idx].stem.clone();
        let gjf_text = self.batch_queue[idx].gjf_text.clone();
        let work_dir = self.batch_queue[idx].work_dir.clone();
        let backend_name = self.batch_queue[idx].backend.clone();
        let start_step = self.batch_queue[idx].start_step;

        self.active_job_id = Some(id);
        self.active_started_at = Some(Instant::now());
        self.is_paused_ui = false;
        self.live_output_lines.clear();
        self.live_output_lines.push(format!(
            "Processing Job #{id}: {stem} (backend={backend_name}, start_step={})...",
            start_step + 1
        ));
        self.full_log_text.clear();
        self.scf_trace.clear();
        self.scf_rms_trace.clear();
        self.stage_banner = "Initializing Compute Backend...".into();
        self.status_banner = format!("Processing Job #{id} ({stem})...");
        self.right_tab = RightTab::OutputLog;

        let ctrl = Arc::new(ExecutionControl::default());
        self.active_ctrl = Some(Arc::clone(&ctrl));
        let (tx, rx) = mpsc::channel();
        self.worker_rx = Some(rx);

        thread::spawn(move || {
            let t0 = Instant::now();
            let run_res = (|| -> Result<WorkerJobOutcome, String> {
                let steps = parse_multi_step_gjf(&gjf_text).map_err(|e| e.to_string())?;
                let req = parse_backend_request(&backend_name).map_err(|e| e.to_string())?;
                let backend = create_compute_backend(req).map_err(|e| e.to_string())?;

                let _ = tx.send(WorkerMessage::StreamLine {
                    line: format!(
                        "Backend active: {:?} ({}) | GPU Mandatory = {}",
                        backend.capabilities().backend,
                        backend.capabilities().device_name,
                        matches!(req, compute_backend::BackendRequest::Cuda | compute_backend::BackendRequest::CudaRequired)
                    ),
                    scf_energy_ha: None,
                    rms_dp: None,
                    stage: Some(format!("Running on {:?}", backend.capabilities().backend)),
                });

                let mut on_progress = |ev: ProgressEvent<'_>| match ev {
                    ProgressEvent::ScfCycle(cyc) => {
                        let _ = tx.send(WorkerMessage::StreamLine {
                            line: format!(
                                "  SCF Cycle {:>3}: E = {:18.12} Eh | dE = {:10.3e} | RMS(dP) = {:9.2e}",
                                cyc.cycle,
                                cyc.total_energy_ha,
                                cyc.delta_energy_ha,
                                cyc.rms_density_change
                            ),
                            scf_energy_ha: Some(cyc.total_energy_ha),
                            rms_dp: Some(cyc.rms_density_change),
                            stage: Some(format!("SCF Cycle {} ({:.8} Eh)", cyc.cycle, cyc.total_energy_ha)),
                        });
                    }
                    ProgressEvent::OptStep(step) => {
                        let _ = tx.send(WorkerMessage::StreamLine {
                            line: format!(
                                "  Opt Step {:>3}:  E = {:16.10} Eh | MaxF = {:.6} | RMSF = {:.6} | Conv = {}",
                                step.step,
                                step.energy_ha,
                                step.max_force,
                                step.rms_force,
                                step.converged
                            ),
                            scf_energy_ha: None,
                            rms_dp: None,
                            stage: Some(format!("Opt Step {} (MaxF={:.5})", step.step, step.max_force)),
                        });
                    }
                    ProgressEvent::Stage(msg) => {
                        let _ = tx.send(WorkerMessage::StreamLine {
                            line: format!("==> {msg}"),
                            scf_energy_ha: None,
                            rms_dp: None,
                            stage: Some(msg.to_string()),
                        });
                    }
                };

                let executed = execute_multi_step_deck(
                    &steps,
                    start_step,
                    backend.as_ref(),
                    Some(&ctrl),
                    &mut on_progress,
                )
                .map_err(|e| e.to_string())?;

                fs::create_dir_all(&work_dir).map_err(|e| e.to_string())?;
                let gjf_out = work_dir.join(format!("{stem}_{id}.gjf"));
                let _ = fs::write(&gjf_out, &gjf_text);

                let log_path = work_dir.join(format!("{stem}_{id}.log"));
                let fchk_path = executed
                    .fchk_text
                    .as_ref()
                    .map(|_| work_dir.join(format!("{stem}_{id}.fchk")));
                let ochk_path = executed
                    .checkpoint
                    .as_ref()
                    .map(|_| work_dir.join(format!("{stem}_{id}.ochk")));
                write_executed_artifacts(
                    &log_path,
                    fchk_path.as_deref(),
                    ochk_path.as_deref(),
                    &executed,
                )
                .map_err(|e| e.to_string())?;

                Ok((executed, log_path, fchk_path, ochk_path))
            })();

            let _ = tx.send(WorkerMessage::Finished {
                job_id: id,
                elapsed_secs: t0.elapsed().as_secs_f64(),
                result: Box::new(run_res),
            });
        });
    }

    fn pause_active_job(&mut self) {
        if let Some(ctrl) = &self.active_ctrl {
            ctrl.pause.store(true, Ordering::SeqCst);
            self.is_paused_ui = true;
            self.stage_banner = "Paused by user".into();
            self.status_banner = "Paused — click Resume to continue or Kill to stop.".into();
        }
    }

    fn pause_next_link(&mut self) {
        if let Some(ctrl) = &self.active_ctrl {
            ctrl.pause_next_step.store(true, Ordering::SeqCst);
            self.status_banner = "Will pause cleanly at next Opt / --Link1-- step boundary...".into();
        }
    }

    fn resume_active_job(&mut self) {
        if let Some(ctrl) = &self.active_ctrl {
            ctrl.pause_next_step.store(false, Ordering::SeqCst);
            ctrl.pause.store(false, Ordering::SeqCst);
            self.is_paused_ui = false;
            self.stage_banner = "Resumed execution...".into();
            self.status_banner = "Resumed calculation.".into();
        }
    }

    fn kill_active_job(&mut self) {
        if let Some(ctrl) = &self.active_ctrl {
            ctrl.cancel.store(true, Ordering::SeqCst);
            ctrl.pause.store(false, Ordering::SeqCst);
            self.is_paused_ui = false;
            self.status_banner = "Kill signal sent...".into();
        }
    }

    fn kill_batch(&mut self) {
        self.batch_running = false;
        self.kill_active_job();
    }

    fn poll_worker(&mut self) {
        if let Some(rx) = &self.prewarm_rx
            && let Ok(msg) = rx.try_recv()
        {
            self.prewarm_status = msg;
            self.prewarm_rx = None;
        }

        let mut drained = Vec::new();
        if let Some(rx) = &self.worker_rx {
            while let Ok(msg) = rx.try_recv() {
                drained.push(msg);
            }
        }
        let mut finished_event = None;
        for msg in drained {
            match msg {
                WorkerMessage::StreamLine {
                    line,
                    scf_energy_ha,
                    rms_dp,
                    stage,
                } => {
                    self.live_output_lines.push(line);
                    if self.live_output_lines.len() > 500 {
                        self.live_output_lines.remove(0);
                    }
                    if let Some(e) = scf_energy_ha {
                        self.scf_trace.push(e);
                    }
                    if let Some(r) = rms_dp {
                        self.scf_rms_trace.push(r);
                    }
                    if let Some(s) = stage {
                        self.stage_banner = s;
                    }
                }
                WorkerMessage::Finished {
                    job_id,
                    elapsed_secs,
                    result,
                } => {
                    finished_event = Some((job_id, elapsed_secs, *result));
                }
            }
        }

        if let Some((job_id, elapsed_secs, result)) = finished_event {
            let was_cancelled = self
                .active_ctrl
                .as_ref()
                .is_some_and(|f| f.cancel.load(Ordering::Relaxed));
            self.active_job_id = None;
            self.active_started_at = None;
            self.active_ctrl = None;
            self.worker_rx = None;
            self.is_paused_ui = false;

            match result {
                Ok((executed, log_path, fchk_path, ochk_path)) => {
                    self.full_log_text = executed.log_text.clone();
                    self.selected_log_path = Some(log_path.clone());
                    self.selected_fchk_path = fchk_path.clone();
                    self.selected_checkpoint_path = ochk_path.clone();
                    self.last_gpu_telemetry = executed.gpu_telemetry.clone();
                    self.stage_banner = "Processing Complete.".into();
                    self.status_banner = format!("{} ({elapsed_secs:.2} s)", executed.summary_line);

                    // Populate 3D results snapshot cleanly
                    let mut snap = ActiveResultsSnapshot {
                        molecule: Some(executed.final_molecule.clone()),
                        total_energy_ha: Some(executed.total_energy_ha),
                        dipole_au: executed.checkpoint.as_ref().map(|c| c.rhf.dipole_au),
                        gradient_au: executed.gradient_au.clone(),
                        scf_energies: self.scf_trace.clone(),
                        scf_rms_dp: self.scf_rms_trace.clone(),
                        opt_steps: executed
                            .checkpoint
                            .as_ref()
                            .map(|c| c.opt_steps.clone())
                            .unwrap_or_default(),
                        freq_result: executed
                            .checkpoint
                            .as_ref()
                            .and_then(|c| c.frequency_result.clone()),
                        orbital_energies_ha: executed
                            .checkpoint
                            .as_ref()
                            .map(|c| c.rhf.orbital_energies_ha.clone())
                            .unwrap_or_default(),
                        n_occ: executed.checkpoint.as_ref().map_or(0, |c| c.rhf.n_occ),
                        active_cube: self.results_snapshot.active_cube.clone(),
                        scan_points: executed
                            .json_payload
                            .get("scan")
                            .and_then(|s| s.get("points"))
                            .and_then(|v| v.as_array())
                            .map(|arr| {
                                arr.iter()
                                    .enumerate()
                                    .filter_map(|(i, p)| {
                                        let e = p.get("energy_ha")?.as_f64()?;
                                        let x = p
                                            .get("parameter_values_au")
                                            .and_then(|a| a.as_array())
                                            .and_then(|a| a.first())
                                            .and_then(|v| v.as_f64())
                                            .unwrap_or(i as f64);
                                        Some((x, e))
                                    })
                                    .collect()
                            })
                            .unwrap_or_default(),
                        irc_points: executed
                            .json_payload
                            .get("irc")
                            .and_then(|s| s.get("points"))
                            .and_then(|v| v.as_array())
                            .map(|arr| {
                                arr.iter()
                                    .filter_map(|p| {
                                        let s = p.get("reaction_coord_amu_sqrt_bohr")?.as_f64()?;
                                        let e = p.get("energy_ha")?.as_f64()?;
                                        Some((s, e))
                                    })
                                    .collect()
                            })
                            .unwrap_or_default(),
                        nmr_shieldings: executed
                            .json_payload
                            .get("nmr")
                            .and_then(|n| n.get("atom_shieldings"))
                            .and_then(|v| v.as_array())
                            .map(|arr| {
                                arr.iter()
                                    .filter_map(|a| {
                                        let idx = a.get("atom_index")?.as_u64()?;
                                        let sym = a.get("symbol")?.as_str()?;
                                        let iso = a.get("isotropic_ppm")?.as_f64()?;
                                        Some((format!("{sym}{}", idx + 1), iso))
                                    })
                                    .collect()
                            })
                            .unwrap_or_default(),
                        raman_modes: executed
                            .json_payload
                            .get("raman")
                            .and_then(|r| r.get("modes"))
                            .and_then(|v| v.as_array())
                            .map(|arr| {
                                arr.iter()
                                    .filter_map(|m| {
                                        let w = m.get("frequency_cm1")?.as_f64()?;
                                        let act = m.get("raman_activity_a4_per_amu")?.as_f64()?;
                                        Some((w, act))
                                    })
                                    .collect()
                            })
                            .unwrap_or_default(),
                        esp_charges: executed
                            .json_payload
                            .get("esp_charges")
                            .and_then(|e| e.get("atomic_charges"))
                            .and_then(|v| v.as_array())
                            .map(|arr| {
                                arr.iter()
                                    .enumerate()
                                    .filter_map(|(i, q)| {
                                        let qv = q.as_f64()?;
                                        let sym = executed
                                            .final_molecule
                                            .atoms
                                            .get(i)
                                            .map(|a| a.element.symbol.to_string())
                                            .unwrap_or_else(|| "X".into());
                                        Some((format!("{sym}{}", i + 1), qv))
                                    })
                                    .collect()
                            })
                            .unwrap_or_default(),
                    };
                    if let Some(chk) = &executed.checkpoint
                        && let Ok(cube) = evaluate_cube_data_with_spin(
                            &chk.molecule,
                            &chk.basis,
                            &chk.rhf,
                            chk.spin_density_matrix.as_deref(),
                            CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
                            CubeGridQuality::Coarse,
                        )
                    {
                        snap.active_cube = Some(cube);
                    }
                    self.results_snapshot = snap;

                    if let Some(entry) = self.batch_queue.iter_mut().find(|j| j.id == job_id) {
                        entry.status = BatchStatus::Completed;
                        entry.elapsed_secs = elapsed_secs;
                        entry.energy_ha = Some(executed.total_energy_ha);
                        entry.summary = executed.summary_line;
                        entry.log_text = executed.log_text;
                        entry.log_path = Some(log_path);
                        entry.fchk_path = fchk_path;
                        entry.ochk_path = ochk_path;
                    }
                }
                Err(err) => {
                    let final_status = if was_cancelled {
                        BatchStatus::Cancelled
                    } else {
                        BatchStatus::Failed
                    };
                    self.live_output_lines
                        .push(format!("Error termination of OpenQC-RS: {err}"));
                    self.stage_banner = "Terminated with error".into();
                    self.status_banner = format!("Job #{job_id} terminated: {err}");
                    if let Some(entry) = self.batch_queue.iter_mut().find(|j| j.id == job_id) {
                        entry.status = final_status;
                        entry.elapsed_secs = elapsed_secs;
                        entry.summary = err;
                    }
                }
            }

            if self.batch_running {
                self.start_next_pending_batch_job();
            }
        }
    }

    fn run_inline_benchmark(&mut self) {
        self.benchmark_report.clear();
        let n = 512usize;
        let mut a = Matrix64::zeros(n, n);
        let mut b = Matrix64::zeros(n, n);
        for r in 0..n {
            for c in 0..n {
                a.set(r, c, ((r * 13 + c * 7 + 1) as f64 * 0.031).sin());
                b.set(r, c, ((r * 5 + c * 19 + 3) as f64 * 0.027).cos());
            }
        }
        let cpu = CpuReferenceBackend::detect();
        let t0 = Instant::now();
        match cpu.matmul(&a, &b) {
            Ok(c_cpu) => {
                let cpu_ms = t0.elapsed().as_secs_f64() * 1000.0;
                self.benchmark_report.push(format!(
                    "CPU ({}) 512x512 FP64 DGEMM: {cpu_ms:.2} ms",
                    cpu.capabilities().device_name
                ));
                if !probe_cuda_devices().is_empty()
                    && let Ok(cuda) = CudaComputeBackend::new(self.preferences.cuda_ordinal)
                    && cuda.matmul(&a, &b).is_ok()
                {
                    let t1 = Instant::now();
                    if let Ok(c_gpu) = cuda.matmul(&a, &b) {
                        let gpu_ms = t1.elapsed().as_secs_f64() * 1000.0;
                        let mut max_err = 0.0_f64;
                        for r in 0..n {
                            for c in 0..n {
                                max_err = max_err.max((c_cpu.get(r, c) - c_gpu.get(r, c)).abs());
                            }
                        }
                        self.benchmark_report.push(format!(
                            "CUDA ({}) 512x512 FP64 DGEMM: {gpu_ms:.2} ms | max|C_gpu - C_cpu| = {max_err:.3e}",
                            cuda.capabilities().device_name
                        ));
                    }
                }
            }
            Err(e) => self.benchmark_report.push(format!("Benchmark error: {e}")),
        }
    }

    fn launch_external_editor(&mut self, target_log: bool) {
        let path_opt = if target_log {
            self.selected_log_path.clone()
        } else {
            let p = PathBuf::from(&self.work_dir).join(format!("{}_edit.gjf", self.job_stem));
            let _ = fs::create_dir_all(&self.work_dir);
            let _ = fs::write(&p, &self.gjf_text);
            Some(p)
        };
        let Some(target) = path_opt else {
            self.status_banner = "No output file available yet.".into();
            return;
        };
        let ed = self.preferences.ascii_editor.trim();
        if ed.is_empty() {
            return;
        }
        match std::process::Command::new(ed).arg(&target).spawn() {
            Ok(_) => self.status_banner = format!("Opened {} in {ed}", target.display()),
            Err(e) => self.status_banner = format!("Editor launch failed ({ed}): {e}"),
        }
    }

    fn launch_molecular_workbench(&mut self) {
        let custom = self.preferences.pdb_viewer.trim();
        let exe = if !custom.is_empty() && PathBuf::from(custom).is_file() {
            Some(PathBuf::from(custom))
        } else {
            find_workbench_exe()
        };
        let Some(wb) = exe else {
            self.status_banner = "Molecular-Workbench / PDB Viewer not found; configure path in File -> Preferences.".into();
            return;
        };
        let mut cmd = std::process::Command::new(&wb);
        if let Some(fp) = &self.selected_fchk_path
            && fp.exists()
        {
            cmd.arg(fp);
        } else if let Some(lp) = &self.selected_log_path
            && lp.exists()
        {
            cmd.arg(lp);
        }
        match cmd.spawn() {
            Ok(_) => self.status_banner = format!("Launched Viewer ({})", wb.display()),
            Err(e) => self.status_banner = format!("Failed to launch Viewer: {e}"),
        }
    }

    fn handle_shortcuts(&mut self, ctx: &egui::Context) {
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::N)) {
            self.new_blank_job();
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::O)) {
            self.open_job_dialog();
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::P)) {
            self.preferences.open = true;
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::R))
            && self.validate_current_deck().is_ok()
        {
            self.enqueue_current_job(true);
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::K)) {
            self.kill_active_job();
        }
        if ctx.input(|i| i.key_pressed(egui::Key::F1)) {
            self.help.drawer_open = true;
        }
    }

    fn new_blank_job(&mut self) {
        self.job_stem = format!("openqc_job_{}", self.next_job_id);
        self.gjf_text = format!(
            "%mem={}\n%nprocshared={}\n{}\n\nNew Quantum Chemistry Job\n\n0 1\n\n",
            self.preferences.default_mem,
            self.preferences.nproc_default,
            self.preferences.default_route
        );
        self.sync_step_forms_from_gjf();
        self.editor_mode = EditorViewMode::StructuredG09W;
        self.status_banner = "Started new blank Job Entry.".into();
    }

    fn open_job_dialog(&mut self) {
        if let Some(p) = rfd::FileDialog::new()
            .add_filter("Gaussian Input / Batch", &["gjf", "com", "bcf"])
            .pick_file()
            && let Ok(txt) = fs::read_to_string(&p)
        {
            if p.extension().is_some_and(|e| e.eq_ignore_ascii_case("bcf")) {
                self.load_bcf_text(&txt);
            } else {
                self.gjf_text = txt;
                self.sync_step_forms_from_gjf();
                if let Some(stem) = p.file_stem().and_then(|s| s.to_str()) {
                    self.job_stem = stem.to_string();
                }
                self.status_banner = format!("Loaded {}", p.display());
            }
        }
    }

    fn load_bcf_text(&mut self, txt: &str) {
        let mut added = 0usize;
        for line in txt.lines() {
            let t = line.trim();
            if t.is_empty() || t.starts_with('!') || t.starts_with('#') {
                continue;
            }
            let p = PathBuf::from(t.split(',').next().unwrap_or(t).trim());
            if let Ok(gjf) = fs::read_to_string(&p) {
                let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or("batch").to_string();
                let id = self.next_job_id;
                self.next_job_id += 1;
                self.batch_queue.push(BatchJobEntry {
                    id,
                    stem,
                    gjf_text: gjf,
                    work_dir: PathBuf::from(&self.work_dir),
                    backend: self.effective_backend_name().to_string(),
                    start_step: 0,
                    status: BatchStatus::Pending,
                    elapsed_secs: 0.0,
                    energy_ha: None,
                    summary: "Loaded from .bcf".into(),
                    log_text: String::new(),
                    log_path: None,
                    fchk_path: None,
                    ochk_path: None,
                });
                added += 1;
            }
        }
        self.right_tab = RightTab::BatchQueue;
        self.status_banner = format!("Loaded {added} batch entries from .bcf");
    }
}

fn find_workbench_exe() -> Option<PathBuf> {
    let name = if cfg!(windows) {
        "molecular-workbench.exe"
    } else {
        "molecular-workbench"
    };
    if let Ok(cur) = std::env::current_exe()
        && let Some(dir) = cur.parent()
    {
        for rel in [
            dir.join(name),
            dir.join("../../../GaussView-OSS/target/release").join(name),
            dir.join("../../../GaussView-OSS/target/debug").join(name),
        ] {
            if rel.is_file() {
                return Some(rel);
            }
        }
    }
    None
}

impl eframe::App for OpenQcGuiApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.help.begin_frame();
        self.handle_shortcuts(&ctx);
        self.poll_worker();
        if self.active_job_id.is_some() || self.prewarm_rx.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_millis(80));
        }

        // 1. Top Menu Bar + G09W-style Execution Toolbar
        egui::Panel::top("openqc_menu_toolbar").show(ui, |ui| {
            egui::MenuBar::new().ui(ui, |ui| {
                ui.menu_button("File", |ui| {
                    let r_new = ui.button("New   Ctrl+N");
                    self.help.bind(ui, &r_new, HelpTopic::NewJob);
                    if r_new.clicked() {
                        self.new_blank_job();
                        ui.close();
                    }
                    let r_open = ui.button("Open...   Ctrl+O");
                    self.help.bind(ui, &r_open, HelpTopic::OpenJob);
                    if r_open.clicked() {
                        self.open_job_dialog();
                        ui.close();
                    }
                    let r_mod = ui.button("Modify...   Ctrl+M");
                    self.help.bind(ui, &r_mod, HelpTopic::ModifyJob);
                    if r_mod.clicked() {
                        self.editor_mode = EditorViewMode::StructuredG09W;
                        self.sync_step_forms_from_gjf();
                        ui.close();
                    }
                    ui.separator();
                    ui.menu_button("Load Sample Deck", |ui| {
                        for sample in SAMPLE_DECKS {
                            if ui.button(sample.label).clicked() {
                                self.load_sample_deck(sample.stem, sample.gjf);
                                ui.close();
                            }
                        }
                    });
                    if ui.button("Save .gjf...").clicked() {
                        if let Some(p) = rfd::FileDialog::new()
                            .set_file_name(format!("{}.gjf", self.job_stem))
                            .save_file()
                            && fs::write(&p, &self.gjf_text).is_ok()
                        {
                            self.status_banner = format!("Saved {}", p.display());
                        }
                        ui.close();
                    }
                    ui.separator();
                    let r_pref = ui.button("Preferences   Ctrl+P");
                    self.help.bind(ui, &r_pref, HelpTopic::Preferences);
                    if r_pref.clicked() {
                        self.preferences.open = true;
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("Exit   Alt+F4").clicked() {
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                });

                ui.menu_button("Process", |ui| {
                    let valid = self.validate_current_deck().is_ok();
                    let is_active = self.active_job_id.is_some();
                    let r_run = ui.add_enabled(valid, egui::Button::new("Begin Processing   Ctrl+R"));
                    self.help.bind(ui, &r_run, HelpTopic::BeginProcessing);
                    if r_run.clicked() {
                        self.enqueue_current_job(true);
                        ui.close();
                    }
                    ui.separator();
                    let r_pause = ui.add_enabled(is_active && !self.is_paused_ui, egui::Button::new("Pause"));
                    self.help.bind(ui, &r_pause, HelpTopic::PauseJob);
                    if r_pause.clicked() {
                        self.pause_active_job();
                        ui.close();
                    }
                    let r_pnext = ui.add_enabled(is_active, egui::Button::new("Pause @Next Link"));
                    self.help.bind(ui, &r_pnext, HelpTopic::PauseNextLink);
                    if r_pnext.clicked() {
                        self.pause_next_link();
                        ui.close();
                    }
                    let r_res = ui.add_enabled(self.is_paused_ui, egui::Button::new("Resume"));
                    self.help.bind(ui, &r_res, HelpTopic::ResumeJob);
                    if r_res.clicked() {
                        self.resume_active_job();
                        ui.close();
                    }
                    ui.separator();
                    let r_kill = ui.add_enabled(is_active, egui::Button::new("Kill Job   Ctrl+K"));
                    self.help.bind(ui, &r_kill, HelpTopic::KillJob);
                    if r_kill.clicked() {
                        self.kill_active_job();
                        ui.close();
                    }
                    let r_eb = ui.add_enabled(self.batch_running, egui::Button::new("End Batch"));
                    self.help.bind(ui, &r_eb, HelpTopic::EndBatch);
                    if r_eb.clicked() {
                        self.batch_running = false;
                        self.status_banner = "Batch will stop after current job completes.".into();
                        ui.close();
                    }
                    let r_kb = ui.add_enabled(is_active || self.batch_running, egui::Button::new("Kill Batch"));
                    self.help.bind(ui, &r_kb, HelpTopic::KillBatch);
                    if r_kb.clicked() {
                        self.kill_batch();
                        ui.close();
                    }
                });

                ui.menu_button("Utilities", |ui| {
                    let r_bl = ui.button("Edit Batch List");
                    self.help.bind(ui, &r_bl, HelpTopic::EditBatchList);
                    if r_bl.clicked() {
                        self.right_tab = RightTab::BatchQueue;
                        ui.close();
                    }
                    ui.separator();
                    for (lbl, tab, topic) in [
                        ("NewZMat (Z-Matrix / XYZ / PDB)", UtilityTab::NewZMat, HelpTopic::NewZMat),
                        ("CubeGen (Density / ESP / MO)", UtilityTab::CubeGen, HelpTopic::CubeGen),
                        ("CubMan (Cube Math)", UtilityTab::CubMan, HelpTopic::CubMan),
                        ("FreqChk (Thermo / Isotopes)", UtilityTab::FreqChk, HelpTopic::FreqChk),
                        ("FormChk (.ochk -> .fchk)", UtilityTab::Checkpoints, HelpTopic::FormChk),
                        ("UnFchk (.fchk Inspector)", UtilityTab::Checkpoints, HelpTopic::UnFchk),
                        ("ChkChk (Checkpoint Summary)", UtilityTab::Checkpoints, HelpTopic::ChkChk),
                        ("C8609 / Format Converter", UtilityTab::Checkpoints, HelpTopic::FormatConverter),
                    ] {
                        let r = ui.button(lbl);
                        self.help.bind(ui, &r, topic);
                        if r.clicked() {
                            self.utilities.tab = tab;
                            self.utilities.open = true;
                            ui.close();
                        }
                    }
                    ui.separator();
                    let r_vw = ui.button("External PDB / Molecular-Workbench Viewer");
                    self.help.bind(ui, &r_vw, HelpTopic::ExternalViewer);
                    if r_vw.clicked() {
                        self.launch_molecular_workbench();
                        ui.close();
                    }
                });

                ui.menu_button("View", |ui| {
                    ui.checkbox(&mut self.preferences.show_toolbar, "Toolbar");
                    ui.checkbox(&mut self.preferences.show_output_pane, "Processing Output");
                    ui.checkbox(&mut self.preferences.show_status_bar, "Status Bar");
                    ui.separator();
                    if ui.button("3D Results Visualizer").clicked() {
                        self.right_tab = RightTab::Results3D;
                        ui.close();
                    }
                    if ui.button("Editor (Open .gjf externally)").clicked() {
                        self.launch_external_editor(false);
                        ui.close();
                    }
                    if ui
                        .add_enabled(self.selected_log_path.is_some(), egui::Button::new("Editor -> Output File"))
                        .clicked()
                    {
                        self.launch_external_editor(true);
                        ui.close();
                    }
                });

                ui.menu_button("Help", |ui| {
                    if ui.button("Contents & Interactive Tutorials   F1").clicked() {
                        self.help.drawer_open = true;
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("About OpenQC-RS...").clicked() {
                        self.about_open = true;
                        ui.close();
                    }
                });
            });

            if self.preferences.show_toolbar {
                ui.separator();
                let valid = self.validate_current_deck().is_ok();
                let is_active = self.active_job_id.is_some();
                ui.horizontal_wrapped(|ui| {
                    let b_open = ui.button("Open");
                    self.help.bind(ui, &b_open, HelpTopic::OpenJob);
                    if b_open.clicked() {
                        self.open_job_dialog();
                    }

                    let b_run = ui.add_enabled(
                        valid,
                        egui::Button::new(RichText::new("▶ Run").strong().color(Color32::LIGHT_GREEN)),
                    );
                    self.help.bind(ui, &b_run, HelpTopic::BeginProcessing);
                    if b_run.clicked() {
                        self.enqueue_current_job(true);
                    }

                    let b_pause = ui.add_enabled(is_active && !self.is_paused_ui, egui::Button::new("⏸ Pause"));
                    self.help.bind(ui, &b_pause, HelpTopic::PauseJob);
                    if b_pause.clicked() {
                        self.pause_active_job();
                    }

                    let b_pnext = ui.add_enabled(is_active, egui::Button::new("⏸→ Next"));
                    self.help.bind(ui, &b_pnext, HelpTopic::PauseNextLink);
                    if b_pnext.clicked() {
                        self.pause_next_link();
                    }

                    let b_res = ui.add_enabled(self.is_paused_ui, egui::Button::new("▶ Resume"));
                    self.help.bind(ui, &b_res, HelpTopic::ResumeJob);
                    if b_res.clicked() {
                        self.resume_active_job();
                    }

                    let b_kill = ui.add_enabled(
                        is_active,
                        egui::Button::new(RichText::new("■ Kill").color(Color32::LIGHT_RED)),
                    );
                    self.help.bind(ui, &b_kill, HelpTopic::KillJob);
                    if b_kill.clicked() {
                        self.kill_active_job();
                    }

                    ui.separator();

                    let b_batch = ui.button("Add to Batch");
                    self.help.bind(ui, &b_batch, HelpTopic::EditBatchList);
                    if b_batch.clicked() {
                        self.enqueue_current_job(false);
                    }

                    let b_viz3d = ui.button("3D Results");
                    self.help.bind(ui, &b_viz3d, HelpTopic::Viz3DMolecule);
                    if b_viz3d.clicked() {
                        self.right_tab = RightTab::Results3D;
                    }

                    let b_wb = ui.button("Workbench");
                    self.help.bind(ui, &b_wb, HelpTopic::ExternalViewer);
                    if b_wb.clicked() {
                        self.launch_molecular_workbench();
                    }

                    ui.separator();

                    let gpu_col = if self.preferences.gpu_mandatory {
                        Color32::from_rgb(100, 230, 145)
                    } else {
                        Color32::LIGHT_BLUE
                    };
                    let r_gpu = ui.checkbox(
                        &mut self.preferences.gpu_mandatory,
                        RichText::new("GPU Mandatory").strong().color(gpu_col),
                    );
                    self.help.bind(ui, &r_gpu, HelpTopic::GpuMandatory);

                    let b_help = ui.button("? Tutorials (F1)");
                    if b_help.clicked() {
                        self.help.drawer_open = true;
                    }
                });

                // G09W-style Live Status Telemetry Header
                ui.separator();
                ui.horizontal_wrapped(|ui| {
                    let pending = self.batch_queue.iter().filter(|j| j.status == BatchStatus::Pending).count();
                    ui.label(RichText::new("Batch Data:").strong().small());
                    ui.monospace(format!("{} queued ({pending} pending)", self.batch_queue.len()));
                    ui.separator();
                    ui.label(RichText::new("Active Job:").strong().small());
                    ui.monospace(self.active_job_id.map_or_else(|| "None".into(), |id| format!("#{id} ({})", self.job_stem)));
                    ui.separator();
                    ui.label(RichText::new("Processing:").strong().small());
                    ui.monospace(self.effective_backend_name());
                    ui.separator();
                    ui.label(RichText::new("Output File:").strong().small());
                    ui.monospace(
                        self.selected_log_path
                            .as_ref()
                            .and_then(|p| p.file_name())
                            .and_then(|s| s.to_str())
                            .unwrap_or("None"),
                    );
                });
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Run Progress:").strong().small());
                    let frac = if self.active_job_id.is_some() {
                        ((self.scf_trace.len() as f32) / 14.0).clamp(0.08, 0.92)
                    } else if self.stage_banner.contains("Complete") {
                        1.0
                    } else {
                        0.0
                    };
                    ui.add(egui::ProgressBar::new(frac).desired_width(220.0).text(&self.stage_banner));
                    ui.label(RichText::new(&self.prewarm_status).small().color(Color32::LIGHT_GRAY));
                });
            }
        });

        // 2. Bottom Status Bar (G09W context-sensitive hint + elapsed clock)
        if self.preferences.show_status_bar {
            egui::Panel::bottom("openqc_status_bar").show(ui, |ui| {
                ui.horizontal(|ui| {
                    if let Some(t0) = self.active_started_at {
                        ui.label(RichText::new(format!("⏱ {:.1}s", t0.elapsed().as_secs_f64())).monospace());
                        ui.separator();
                    }
                    ui.label(RichText::new(&self.help.status_bar_hint).small().color(Color32::from_rgb(170, 210, 255)));
                    ui.separator();
                    ui.label(RichText::new(&self.status_banner).small());
                });
            });
        }

        // 3. Left Panel: Structured G09W Job Entry / Route Builder + Raw .gjf Editor
        egui::Panel::left("openqc_job_editor")
            .resizable(true)
            .default_size(450.0)
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.heading("Job Entry & Route");
                    ui.separator();
                    let r_s = ui.selectable_value(&mut self.editor_mode, EditorViewMode::StructuredG09W, "Structured (G09W)");
                    self.help.bind(ui, &r_s, HelpTopic::NewJob);
                    let r_r = ui.selectable_value(&mut self.editor_mode, EditorViewMode::RawRouteBuilder, "Route Builder & Raw");
                    self.help.bind(ui, &r_r, HelpTopic::RouteSection);
                });
                ui.separator();

                ui.horizontal(|ui| {
                    ui.label("Job Name:");
                    ui.text_edit_singleline(&mut self.job_stem);
                    ui.label("Sample:");
                    egui::ComboBox::from_id_salt("sample_deck_combo")
                        .selected_text("Pick Preset...")
                        .show_ui(ui, |ui| {
                            for sample in SAMPLE_DECKS {
                                if ui.button(sample.label).clicked() {
                                    self.load_sample_deck(sample.stem, sample.gjf);
                                }
                            }
                        });
                });

                match self.editor_mode {
                    EditorViewMode::StructuredG09W => {
                        ui.horizontal_wrapped(|ui| {
                            let r_add = ui.button("Additional Steps");
                            self.help.bind(ui, &r_add, HelpTopic::AdditionalSteps);
                            if r_add.clicked() {
                                self.step_forms.push(JobStepForm {
                                    link0_section: format!("%chk={}.chk", self.job_stem),
                                    route_section: "#P B3LYP/6-31G(d) Freq Geom=AllCheck Guess=Read".into(),
                                    title_section: format!("Step {} Follow-up", self.step_forms.len() + 1),
                                    charge_mult: String::new(),
                                    molecule_spec: String::new(),
                                });
                                self.active_step_idx = self.step_forms.len() - 1;
                                self.sync_gjf_from_step_forms();
                            }
                            ui.monospace(format!("Add'l: {}", self.step_forms.len().saturating_sub(1)));
                            for s_idx in 0..self.step_forms.len() {
                                ui.selectable_value(&mut self.active_step_idx, s_idx, format!("Step {}", s_idx + 1));
                            }
                            if self.step_forms.len() > 1 && ui.small_button("Remove Step").clicked() {
                                self.step_forms.remove(self.active_step_idx);
                                self.active_step_idx = self.active_step_idx.min(self.step_forms.len().saturating_sub(1));
                                self.sync_gjf_from_step_forms();
                            }
                        });

                        ui.horizontal(|ui| {
                            ui.label("Set-Start:");
                            let max_s = self.step_forms.len().max(1);
                            let r_ss = ui.add(egui::DragValue::new(&mut self.start_step_one_based).range(1..=max_s).prefix("Step "));
                            self.help.bind(ui, &r_ss, HelpTopic::SetStart);

                            let r_cr = ui.button("✓ Check-Route");
                            self.help.bind(ui, &r_cr, HelpTopic::CheckRoute);
                            if r_cr.clicked() {
                                match self.validate_current_deck() {
                                    Ok((_, msg)) => self.status_banner = format!("Check-Route OK: {msg}"),
                                    Err(e) => self.status_banner = format!("Check-Route Error: {e}"),
                                }
                            }

                            if ui.button("Clear Form").clicked() {
                                if let Some(cur) = self.step_forms.get_mut(self.active_step_idx) {
                                    *cur = JobStepForm::default();
                                }
                                self.sync_gjf_from_step_forms();
                            }
                        });

                        ui.separator();
                        egui::ScrollArea::vertical()
                            .id_salt("g09w_structured_form")
                            .max_height(ui.available_height() - 56.0)
                            .show(ui, |ui| {
                                let mut edited = false;
                                if let Some(step) = self.step_forms.get_mut(self.active_step_idx) {
                                    ui.label("% Section (Link 0):");
                                    let r0 = ui.add(egui::TextEdit::multiline(&mut step.link0_section).code_editor().desired_rows(2).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r0, HelpTopic::Link0Section);
                                    edited |= r0.changed();

                                    ui.label("Route Section (#):");
                                    let r1 = ui.add(egui::TextEdit::multiline(&mut step.route_section).code_editor().desired_rows(2).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r1, HelpTopic::RouteSection);
                                    edited |= r1.changed();

                                    ui.label("Title Section:");
                                    let r2 = ui.add(egui::TextEdit::singleline(&mut step.title_section).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r2, HelpTopic::TitleSection);
                                    edited |= r2.changed();

                                    ui.label("Charge & Multiplicity:");
                                    let r3 = ui.add(egui::TextEdit::singleline(&mut step.charge_mult).desired_width(140.0));
                                    self.help.bind(ui, &r3, HelpTopic::ChargeMultiplicity);
                                    edited |= r3.changed();

                                    ui.horizontal(|ui| {
                                        ui.label("Molecule Specification (Angstroms):");
                                        if ui.small_button("NewZMat...").clicked() {
                                            self.utilities.tab = UtilityTab::NewZMat;
                                            self.utilities.open = true;
                                        }
                                    });
                                    let r4 = ui.add(egui::TextEdit::multiline(&mut step.molecule_spec).code_editor().desired_rows(9).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r4, HelpTopic::MoleculeSpec);
                                    edited |= r4.changed();
                                }
                                if edited {
                                    self.sync_gjf_from_step_forms();
                                }
                            });
                    }
                    EditorViewMode::RawRouteBuilder => {
                        egui::Grid::new("route_builder_grid")
                            .num_columns(2)
                            .spacing([8.0, 5.0])
                            .show(ui, |ui| {
                                ui.label("Job Type:");
                                let rb_j = egui::ComboBox::from_id_salt("rb_job")
                                    .selected_text(self.route_builder.job_kind)
                                    .show_ui(ui, |ui| {
                                        for j in [
                                            "SP",
                                            "Force",
                                            "Opt",
                                            "Opt=TS",
                                            "Opt=QST2",
                                            "Opt=QST3",
                                            "Scan (Relaxed)",
                                            "IRC",
                                            "Freq",
                                            "Freq (Raman+Anharm)",
                                            "Opt Freq",
                                        ] {
                                            ui.selectable_value(&mut self.route_builder.job_kind, j, j);
                                        }
                                    });
                                self.help.bind(ui, &rb_j.response, HelpTopic::JobKind);
                                ui.end_row();

                                ui.label("Method:");
                                let rb_m = egui::ComboBox::from_id_salt("rb_method")
                                    .selected_text(self.route_builder.method)
                                    .show_ui(ui, |ui| {
                                        for m in [
                                            "RHF",
                                            "UHF",
                                            "ROHF",
                                            "SVWN5",
                                            "PBE",
                                            "BLYP",
                                            "B3LYP",
                                            "PBE0",
                                            "TPSS",
                                            "M06-2X",
                                            "wB97X-D",
                                            "MP2",
                                            "UMP2",
                                            "CCSD",
                                            "CCSD(T)",
                                            "CASSCF(4,4)",
                                            "CIS",
                                            "TD-DFT (TDA)",
                                            "TD-DFT (RPA)",
                                        ] {
                                            ui.selectable_value(&mut self.route_builder.method, m, m);
                                        }
                                    });
                                self.help.bind(ui, &rb_m.response, HelpTopic::ElectronicMethod);
                                ui.end_row();

                                ui.label("Basis Set:");
                                let rb_b = egui::ComboBox::from_id_salt("rb_basis")
                                    .selected_text(self.route_builder.basis)
                                    .show_ui(ui, |ui| {
                                        for b in ["STO-3G", "3-21G", "6-31G", "6-31G(d)", "def2-SVP", "LANL2DZ", "Gen", "GenECP"] {
                                            ui.selectable_value(&mut self.route_builder.basis, b, b);
                                        }
                                    });
                                self.help.bind(ui, &rb_b.response, HelpTopic::BasisSet);
                                ui.end_row();

                                ui.label("Opt Algorithm:");
                                let rb_opt = egui::ComboBox::from_id_salt("rb_opt_alg")
                                    .selected_text(self.route_builder.opt_algorithm)
                                    .show_ui(ui, |ui| {
                                        for alg in ["TrustRadius BFGS", "ML-Kriging BFGS (Opt=ML)"] {
                                            ui.selectable_value(&mut self.route_builder.opt_algorithm, alg, alg);
                                        }
                                    });
                                self.help.bind(ui, &rb_opt.response, HelpTopic::OptAlgorithmMl);
                                ui.end_row();

                                ui.label("Solvation:");
                                ui.horizontal(|ui| {
                                    let rb_s = egui::ComboBox::from_id_salt("rb_solv")
                                        .selected_text(self.route_builder.solvation)
                                        .show_ui(ui, |ui| {
                                            for s in ["None", "CPCM", "IEFPCM", "COSMO", "SMD"] {
                                                ui.selectable_value(&mut self.route_builder.solvation, s, s);
                                            }
                                        });
                                    self.help.bind(ui, &rb_s.response, HelpTopic::SolvationScrf);
                                    if self.route_builder.solvation != "None" {
                                        egui::ComboBox::from_id_salt("rb_solvent")
                                            .selected_text(self.route_builder.solvent)
                                            .show_ui(ui, |ui| {
                                                for sv in ["Water", "DMSO", "Methanol", "Ethanol", "Acetonitrile", "Chloroform", "Toluene"] {
                                                    ui.selectable_value(&mut self.route_builder.solvent, sv, sv);
                                                }
                                            });
                                    }
                                });
                                ui.end_row();

                                ui.label("Options:");
                                ui.horizontal_wrapped(|ui| {
                                    let r_d3 = ui.checkbox(&mut self.route_builder.dispersion_d3bj, "D3(BJ)");
                                    self.help.bind(ui, &r_d3, HelpTopic::DispersionD3BJ);
                                    let r_tight = ui.checkbox(&mut self.route_builder.scf_tight, "SCF=Tight");
                                    self.help.bind(ui, &r_tight, HelpTopic::ScfTight);
                                    let r_nmr = ui.checkbox(&mut self.route_builder.nmr, "NMR");
                                    self.help.bind(ui, &r_nmr, HelpTopic::NmrAndPopulation);
                                    let r_ch = ui.checkbox(&mut self.route_builder.pop_chelpg, "Pop=CHELPG");
                                    self.help.bind(ui, &r_ch, HelpTopic::NmrAndPopulation);
                                    let r_nbo = ui.checkbox(&mut self.route_builder.pop_nbo, "Pop=NBO");
                                    self.help.bind(ui, &r_nbo, HelpTopic::NmrAndPopulation);
                                    let r_grid = egui::ComboBox::from_id_salt("rb_grid")
                                        .selected_text(self.route_builder.grid)
                                        .show_ui(ui, |ui| {
                                            for g in ["UltraFine", "Fine", "Medium", "Coarse"] {
                                                ui.selectable_value(&mut self.route_builder.grid, g, g);
                                            }
                                        });
                                    self.help.bind(ui, &r_grid.response, HelpTopic::DftGrid);
                                });
                                ui.end_row();

                                ui.label("Backend:");
                                let rb_bk = egui::ComboBox::from_id_salt("rb_backend")
                                    .selected_text(self.effective_backend_name())
                                    .show_ui(ui, |ui| {
                                        for bk in ["cuda-required", "cuda", "auto", "cpu"] {
                                            if ui.selectable_value(&mut self.selected_backend, bk, bk).clicked() {
                                                self.preferences.gpu_mandatory = bk == "cuda-required";
                                            }
                                        }
                                    });
                                self.help.bind(ui, &rb_bk.response, HelpTopic::CudaBackend);
                                ui.end_row();
                            });

                        if ui.button("Apply Route Settings to .gjf").clicked() {
                            self.gjf_text = self.route_builder.apply_to_gjf(&self.gjf_text);
                            self.sync_step_forms_from_gjf();
                        }
                        ui.separator();
                        egui::ScrollArea::vertical()
                            .id_salt("gjf_raw_scroll")
                            .max_height(ui.available_height() - 48.0)
                            .show(ui, |ui| {
                                if ui
                                    .add(egui::TextEdit::multiline(&mut self.gjf_text).code_editor().desired_rows(16).desired_width(f32::INFINITY))
                                    .changed()
                                {
                                    self.sync_step_forms_from_gjf();
                                }
                            });
                    }
                }

                // Live Check-Route badge pinned at bottom of left pane
                ui.separator();
                match self.validate_current_deck() {
                    Ok((_, summary)) => {
                        ui.label(RichText::new(format!("Valid: {summary}")).small().color(Color32::LIGHT_GREEN));
                    }
                    Err(e) => {
                        ui.label(RichText::new(format!("Invalid: {e}")).small().color(Color32::LIGHT_RED));
                    }
                }
            });

        // 4. Central Panel: Processing Output, 3D Results Visualizer, Convergence Plot, Batch Queue, Cubes, Hardware
        egui::CentralPanel::default().show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                let t1 = ui.selectable_value(&mut self.right_tab, RightTab::OutputLog, "Processing Output");
                self.help.bind(ui, &t1, HelpTopic::OutputLog);
                let t2 = ui.selectable_value(&mut self.right_tab, RightTab::Results3D, "3D Results Visualizer");
                self.help.bind(ui, &t2, HelpTopic::Viz3DMolecule);
                let t3 = ui.selectable_value(&mut self.right_tab, RightTab::ConvergencePlot, "Convergence Plot");
                self.help.bind(ui, &t3, HelpTopic::ConvergencePlot);
                let t4 = ui.selectable_value(
                    &mut self.right_tab,
                    RightTab::BatchQueue,
                    format!("Batch Queue ({})", self.batch_queue.len()),
                );
                self.help.bind(ui, &t4, HelpTopic::EditBatchList);
                let t5 = ui.selectable_value(&mut self.right_tab, RightTab::ExportsAndCubes, "Exports & Cubes");
                self.help.bind(ui, &t5, HelpTopic::CubeGen);
                let t6 = ui.selectable_value(&mut self.right_tab, RightTab::HardwareBackends, "Hardware & GPU");
                self.help.bind(ui, &t6, HelpTopic::CudaBackend);
            });
            ui.separator();

            match self.right_tab {
                RightTab::OutputLog => {
                    if !self.preferences.show_output_pane {
                        ui.label("Processing Output panel hidden in View menu.");
                        return;
                    }
                    ui.horizontal(|ui| {
                        ui.label("Find:");
                        let r_find = ui.text_edit_singleline(&mut self.search_query);
                        self.help.bind(ui, &r_find, HelpTopic::FindOutput);
                        if ui.small_button("Clear").clicked() {
                            self.search_query.clear();
                        }
                    });
                    let q = self.search_query.trim().to_ascii_lowercase();
                    egui::ScrollArea::both()
                        .id_salt("output_scroll")
                        .stick_to_bottom(self.preferences.auto_scroll && self.active_job_id.is_some())
                        .show(ui, |ui| {
                            if !self.full_log_text.is_empty() && self.active_job_id.is_none() {
                                if q.is_empty() {
                                    ui.add(
                                        egui::TextEdit::multiline(&mut self.full_log_text.as_str())
                                            .font(egui::FontId::monospace(self.preferences.log_font_size))
                                            .desired_width(f32::INFINITY),
                                    );
                                } else {
                                    for line in self.full_log_text.lines() {
                                        if line.to_ascii_lowercase().contains(&q) {
                                            ui.label(
                                                RichText::new(line)
                                                    .monospace()
                                                    .size(self.preferences.log_font_size)
                                                    .color(Color32::from_rgb(135, 225, 255)),
                                            );
                                        }
                                    }
                                }
                            } else {
                                for line in &self.live_output_lines {
                                    if q.is_empty() || line.to_ascii_lowercase().contains(&q) {
                                        ui.label(
                                            RichText::new(line)
                                                .monospace()
                                                .size(self.preferences.log_font_size),
                                        );
                                    }
                                }
                            }
                        });
                }
                RightTab::Results3D => {
                    self.viz_3d.ui(ui, &self.results_snapshot, &mut self.help);
                }
                RightTab::ConvergencePlot => {
                    if self.scf_trace.is_empty() {
                        ui.label("Run a calculation to observe live SCF total energy convergence (Eh).");
                    } else {
                        let pts: PlotPoints = self
                            .scf_trace
                            .iter()
                            .enumerate()
                            .map(|(idx, &e)| [(idx + 1) as f64, e])
                            .collect();
                        Plot::new("scf_convergence_plot")
                            .x_axis_label("SCF Cycle")
                            .y_axis_label("Total Energy (Eh)")
                            .show(ui, |plot_ui| {
                                plot_ui.line(Line::new("SCF Total Energy", pts));
                            });
                    }
                }
                RightTab::BatchQueue => {
                    ui.horizontal_wrapped(|ui| {
                        let has_pending = self.batch_queue.iter().any(|j| j.status == BatchStatus::Pending);
                        if ui
                            .add_enabled(has_pending && self.active_job_id.is_none(), egui::Button::new("Run All Pending"))
                            .clicked()
                        {
                            self.batch_running = true;
                            self.start_next_pending_batch_job();
                        }
                        if ui.button("Load .bcf...").clicked()
                            && let Some(p) = rfd::FileDialog::new().add_filter("Batch List", &["bcf"]).pick_file()
                            && let Ok(txt) = fs::read_to_string(&p)
                        {
                            self.load_bcf_text(&txt);
                        }
                        if ui.button("Clear Finished").clicked() {
                            self.batch_queue.retain(|j| j.status == BatchStatus::Pending || j.status == BatchStatus::Running);
                        }
                    });
                    ui.separator();
                    let mut run_id = None;
                    let mut load_idx = None;
                    let mut remove_idx = None;
                    let mut swap_pair: Option<(usize, usize)> = None;
                    let len = self.batch_queue.len();

                    egui::ScrollArea::vertical().id_salt("batch_scroll").show(ui, |ui| {
                        for (idx, entry) in self.batch_queue.iter().enumerate() {
                            ui.horizontal(|ui| {
                                let (st_lbl, col) = match entry.status {
                                    BatchStatus::Pending => ("Pending", Color32::GRAY),
                                    BatchStatus::Running => ("Running", Color32::LIGHT_BLUE),
                                    BatchStatus::Completed => ("Completed", Color32::LIGHT_GREEN),
                                    BatchStatus::Failed => ("Failed", Color32::LIGHT_RED),
                                    BatchStatus::Cancelled => ("Cancelled", Color32::YELLOW),
                                };
                                let is_start = idx == self.batch_start_index;
                                if ui.selectable_label(is_start, if is_start { "★ Start" } else { "Set Start" }).clicked() {
                                    self.batch_start_index = idx;
                                }
                                ui.strong(format!("#{} {}", entry.id, entry.stem));
                                ui.label(RichText::new(st_lbl).color(col));
                                ui.monospace(format!("{:.2}s", entry.elapsed_secs));
                                if let Some(e) = entry.energy_ha {
                                    ui.monospace(format!("{e:.10} Eh"));
                                }
                                if idx > 0 && entry.status != BatchStatus::Running && ui.small_button("↑").clicked() {
                                    swap_pair = Some((idx, idx - 1));
                                }
                                if idx + 1 < len && entry.status != BatchStatus::Running && ui.small_button("↓").clicked() {
                                    swap_pair = Some((idx, idx + 1));
                                }
                                if entry.status == BatchStatus::Pending && self.active_job_id.is_none() && ui.small_button("Run").clicked() {
                                    run_id = Some(entry.id);
                                }
                                if !entry.log_text.is_empty() && ui.small_button("Inspect Log").clicked() {
                                    load_idx = Some(idx);
                                }
                                if entry.status != BatchStatus::Running && ui.small_button("Remove").clicked() {
                                    remove_idx = Some(idx);
                                }
                            });
                            ui.label(RichText::new(&entry.summary).small().color(Color32::LIGHT_GRAY));
                            ui.separator();
                        }
                    });
                    if let Some((a, b)) = swap_pair {
                        self.batch_queue.swap(a, b);
                    }
                    if let Some(id) = run_id {
                        self.start_job_by_id(id);
                    }
                    if let Some(idx) = load_idx {
                        let e = &self.batch_queue[idx];
                        self.full_log_text = e.log_text.clone();
                        self.selected_log_path = e.log_path.clone();
                        self.selected_fchk_path = e.fchk_path.clone();
                        self.selected_checkpoint_path = e.ochk_path.clone();
                        self.right_tab = RightTab::OutputLog;
                    }
                    if let Some(idx) = remove_idx {
                        self.batch_queue.remove(idx);
                    }
                }
                RightTab::ExportsAndCubes => {
                    ui.heading("Checkpoint, Formatted Checkpoint & Volumetric Cube Utility");
                    ui.label(format!(
                        "Active .log:  {}",
                        self.selected_log_path.as_ref().map_or_else(|| "None".into(), |p| p.display().to_string())
                    ));
                    ui.label(format!(
                        "Active .fchk: {}",
                        self.selected_fchk_path.as_ref().map_or_else(|| "None".into(), |p| p.display().to_string())
                    ));
                    ui.label(format!(
                        "Active .ochk: {}",
                        self.selected_checkpoint_path.as_ref().map_or_else(|| "None".into(), |p| p.display().to_string())
                    ));
                    ui.horizontal(|ui| {
                        if ui.button("Browse Existing .ochk...").clicked()
                            && let Some(p) = rfd::FileDialog::new().add_filter("OpenQC Checkpoint", &["ochk"]).pick_file()
                        {
                            self.selected_checkpoint_path = Some(p);
                        }
                        if ui.button("Open Utilities Workbench...").clicked() {
                            self.utilities.tab = UtilityTab::CubeGen;
                            self.utilities.open = true;
                        }
                    });
                    ui.separator();
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Scalar Field:");
                        for (idx, lbl) in [
                            (0, "Total Density"),
                            (1, "Spin Density"),
                            (2, "Electrostatic Potential (ESP)"),
                            (3, "HOMO"),
                            (4, "LUMO"),
                            (5, "MO #"),
                        ] {
                            ui.selectable_value(&mut self.cube_kind_idx, idx, lbl);
                        }
                        if self.cube_kind_idx == 5 {
                            ui.add(egui::DragValue::new(&mut self.cube_mo_index).range(1..=9999));
                        }
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Grid Resolution:");
                        ui.selectable_value(&mut self.cube_grid, CubeGridQuality::Coarse, "Coarse (0.35 a0)");
                        ui.selectable_value(&mut self.cube_grid, CubeGridQuality::Medium, "Medium (0.20 a0)");
                        ui.selectable_value(&mut self.cube_grid, CubeGridQuality::Fine, "Fine (0.12 a0)");
                    });
                    ui.horizontal(|ui| {
                        let enabled = self.selected_checkpoint_path.as_ref().is_some_and(|p| p.exists());
                        if ui.add_enabled(enabled, egui::Button::new("Render in 3D Isosurface")).clicked()
                            && let Some(chk_path) = &self.selected_checkpoint_path
                            && let Ok(chk) = NativeCheckpoint::load_from_file(chk_path)
                        {
                            let kind = match self.cube_kind_idx {
                                0 => CubeKind::Density,
                                1 => CubeKind::SpinDensity,
                                2 => CubeKind::PotentialScf,
                                3 => CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
                                4 => CubeKind::MolecularOrbital(chk.rhf.n_occ),
                                _ => CubeKind::MolecularOrbital(self.cube_mo_index.saturating_sub(1)),
                            };
                            match evaluate_cube_data_with_spin(
                                &chk.molecule,
                                &chk.basis,
                                &chk.rhf,
                                chk.spin_density_matrix.as_deref(),
                                kind,
                                self.cube_grid,
                            ) {
                                Ok(cube) => {
                                    let st = cube.stats();
                                    self.cube_status = format!("Rendered {} ({:?}, integral={:.5})", cube.comment2, st.dims, st.integral);
                                    self.results_snapshot.active_cube = Some(cube);
                                    self.viz_3d.mode = VizMode::VolumetricIsosurface3D;
                                    self.right_tab = RightTab::Results3D;
                                }
                                Err(e) => self.cube_status = format!("Cube error: {e}"),
                            }
                        }

                        if ui.add_enabled(enabled, egui::Button::new("Save .cub File...")).clicked()
                            && let Some(chk_path) = &self.selected_checkpoint_path
                            && let Ok(chk) = NativeCheckpoint::load_from_file(chk_path)
                        {
                            let kind = match self.cube_kind_idx {
                                0 => CubeKind::Density,
                                1 => CubeKind::SpinDensity,
                                2 => CubeKind::PotentialScf,
                                3 => CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
                                4 => CubeKind::MolecularOrbital(chk.rhf.n_occ),
                                _ => CubeKind::MolecularOrbital(self.cube_mo_index.saturating_sub(1)),
                            };
                            let default_name = format!("{}_prop.cub", self.job_stem);
                            if let Some(out) = rfd::FileDialog::new().set_file_name(default_name).save_file() {
                                match evaluate_cube_data_with_spin(
                                    &chk.molecule,
                                    &chk.basis,
                                    &chk.rhf,
                                    chk.spin_density_matrix.as_deref(),
                                    kind,
                                    self.cube_grid,
                                ) {
                                    Ok(cube) => {
                                        let st = cube.stats();
                                        let _ = cube.to_file(&out);
                                        self.cube_status = format!("Wrote {} ({:?}, integral={:.6})", out.display(), st.dims, st.integral);
                                        self.results_snapshot.active_cube = Some(cube);
                                    }
                                    Err(e) => self.cube_status = format!("Cube error: {e}"),
                                }
                            }
                        }
                    });
                    if !self.cube_status.is_empty() {
                        ui.label(&self.cube_status);
                    }
                }
                RightTab::HardwareBackends => {
                    ui.heading("Detected Compute Hardware & GPU Telemetry");
                    for cap in &self.capabilities {
                        ui.monospace(format!(
                            "• {:?}: {} | Threads: {} | FP64: {} | VRAM(MiB): {}",
                            cap.backend,
                            cap.device_name,
                            cap.logical_threads,
                            cap.supports_fp64,
                            cap.vram_bytes.map_or_else(|| "N/A".into(), |b| (b / (1024 * 1024)).to_string())
                        ));
                    }
                    ui.separator();
                    if let Some(tel) = &self.last_gpu_telemetry {
                        ui.strong("Latest Job CUDA GPU Execution Telemetry:");
                        ui.monospace(format!(
                            "Device: {} | Kernels: {} | DGEMM calls: {} | HtoD: {:.2} MiB | DtoH: {:.2} MiB | Active GPU Time: {:.2} ms",
                            tel.device_name,
                            tel.kernel_launches,
                            tel.dgemm_calls,
                            (tel.bytes_htod as f64) / (1024.0 * 1024.0),
                            (tel.bytes_dtoh as f64) / (1024.0 * 1024.0),
                            tel.gpu_compute_ms
                        ));
                    }
                    ui.separator();
                    let r_bench = ui.button("Run 512x512 FP64 CPU vs CUDA DGEMM Benchmark");
                    self.help.bind(ui, &r_bench, HelpTopic::GpuBenchmark);
                    if r_bench.clicked() {
                        self.run_inline_benchmark();
                    }
                    for line in &self.benchmark_report {
                        ui.monospace(line);
                    }
                }
            }
        });

        // 5. Floating Windows: Preferences, Scientific Utilities, Tutorials, About, and Interactive Tooltip Card
        if let Some(new_out) = self.preferences.show_window(&ctx, &mut self.help) {
            self.work_dir = new_out;
        }
        if let Some(act) = self.utilities.show_window(
            &ctx,
            self.results_snapshot.molecule.as_ref(),
            self.selected_checkpoint_path.as_ref(),
            self.selected_fchk_path.as_ref(),
            &mut self.help,
        ) {
            match act {
                UtilityAction::SendCartesianToEditor(coords, q, m) => {
                    self.sync_step_forms_from_gjf();
                    if let Some(s) = self.step_forms.first_mut() {
                        s.charge_mult = format!("{q} {m}");
                        s.molecule_spec = coords;
                    }
                    self.sync_gjf_from_step_forms();
                    self.status_banner = "Imported converted Cartesian coordinates into Job Entry.".into();
                }
                UtilityAction::PreviewCubeIn3D(cube) => {
                    self.results_snapshot.active_cube = Some(cube);
                    self.viz_3d.mode = VizMode::VolumetricIsosurface3D;
                    self.right_tab = RightTab::Results3D;
                }
                UtilityAction::UpdateFreqResult(freq, mol) => {
                    self.results_snapshot.freq_result = Some(freq);
                    self.results_snapshot.molecule = Some(mol);
                    self.viz_3d.mode = VizMode::StructureAndModes;
                    self.right_tab = RightTab::Results3D;
                }
            }
        }
        if let Some((stem, gjf)) = self.help.show_tutorial_window(&ctx) {
            self.load_sample_deck(stem, gjf);
        }
        if self.about_open {
            let mut open = self.about_open;
            egui::Window::new("About OpenQC-RS")
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .show(&ctx, |ui| {
                    ui.heading(format!("OpenQC-RS v{}", env!("CARGO_PKG_VERSION")));
                    ui.label("Independent, Open-Source Pure-Rust Quantum Chemistry Engine");
                    ui.label("Dual-licensed under MIT OR Apache-2.0");
                    ui.separator();
                    ui.label("Disclaimer: OpenQC-RS is an independent clean-room open-source project and is not affiliated with, derived from, or endorsed by Gaussian, Inc.");
                });
            self.about_open = open;
        }
        self.help.show_interactive_tooltip(&ctx);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gui_state_validates_deck_enqueues_batch_and_updates_routes() {
        let mut app = OpenQcGuiApp::new();
        let (n_bas, summary) = app.validate_current_deck().expect("default deck must validate");
        assert_eq!(n_bas, 19);
        assert!(summary.contains("B3LYP"));

        app.route_builder.method = "TD-DFT (RPA)";
        app.route_builder.job_kind = "SP";
        app.route_builder.solvation = "CPCM";
        app.gjf_text = app.route_builder.apply_to_gjf(&app.gjf_text);
        app.sync_step_forms_from_gjf();
        let (_, td_summary) = app.validate_current_deck().expect("updated TD-DFT+CPCM deck must validate");
        assert!(td_summary.contains("TD-DFT (RPA)"));

        // Verify multi-step --Link1-- sample deck parses & splits into 2 structured steps
        let link1 = SAMPLE_DECKS[1];
        app.load_sample_deck(link1.stem, link1.gjf);
        assert_eq!(app.step_forms.len(), 2);
        let (_, ml_summary) = app.validate_current_deck().expect("ML --Link1-- deck must validate");
        assert!(ml_summary.contains("Opt=ML"));

        app.enqueue_current_job(false);
        assert_eq!(app.batch_queue.len(), 1);
        assert_eq!(app.batch_queue[0].status, BatchStatus::Pending);

        app.gjf_text = "# BadMethod/STO-3G\n\nbad\n\n0 1\nH 0 0 0\n\n".into();
        assert!(app.validate_current_deck().is_err());
    }
}
