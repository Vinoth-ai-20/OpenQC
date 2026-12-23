//! OpenQC Desktop Workbench (`openqc-gui`):
//! Zed-inspired quantum chemistry IDE with structured job entry,
//! mandatory GPU execution, brief hover tooltips with tutorial links, multi-step
//! `--Link1--` job entry, Pause/Resume controls, file/cube utilities, 3D result graphs,
//! Command Palette (`Ctrl+Shift+P`), and ML-assisted optimization (`Opt=ML`).

mod command_palette;
mod help_catalog;
mod icons;
mod log_index;
mod presets;
mod utilities;
mod viz_3d;
mod zed_theme;
mod zed_workspace;

use std::fs;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::Ordering;
use std::sync::mpsc::{self, Receiver};
use std::thread;
use std::time::Instant;

use basis_sets::{load_builtin_basis, parse_gen_basis_and_ecp};
use command_palette::{CommandPaletteState, PaletteCommand};
use compute_backend::{
    BackendKind, ComputeBackend, CpuReferenceBackend, CudaComputeBackend, DeviceCapabilities,
    GpuTelemetry, create_compute_backend, discover_all_capabilities, probe_cuda_devices,
};
use eframe::egui;
use help_catalog::HelpSystemState;
use input_parser::parse_multi_step_gjf;
use job_runner::{
    ExecutedJob, ExecutionControl, ProgressEvent, parse_backend_request, write_executed_artifacts,
};
use linear_algebra::Matrix64;
use output_writer::{CubeGridQuality, CubeKind, evaluate_cube_data_with_spin};
use presets::{
    JobStepForm, RouteBuilderState, SAMPLE_DECKS, reassemble_gjf_sections, split_gjf_sections,
};
use utilities::{PreferencesState, UtilitiesState};
use viz_3d::{ActiveResultsSnapshot, Viz3dState};
use zed_theme::{UiDensity, ZedThemeMode};

fn main() -> eframe::Result<()> {
    if std::env::args().any(|a| a == "--version" || a == "-V") {
        println!(
            "openqc-gui {} (git {})",
            env!("CARGO_PKG_VERSION"),
            env!("OPENQC_GIT_HASH")
        );
        return Ok(());
    }
    let mut viewport = egui::ViewportBuilder::default()
        .with_title("OpenQC: Quantum Chemistry Workbench")
        .with_inner_size([1440.0, 900.0])
        .with_min_inner_size([1080.0, 680.0]);
    if let Ok(icon) =
        eframe::icon_data::from_png_bytes(include_bytes!("../../../icons/openqc-gui.png"))
    {
        viewport = viewport.with_icon(Arc::new(icon));
    }
    let options = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };
    eframe::run_native(
        "OpenQC",
        options,
        Box::new(|_cc| Ok(Box::new(OpenQcGuiApp::new()))),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EditorViewMode {
    StructuredRoute,
    RawRouteBuilder,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CenterTab {
    JobEditor,
    OutputLog,
    Results3D,
    ConvergencePlot,
    ExportsAndCubes,
    HardwareBackends,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LeftDockTab {
    ExplorerAndBatch,
    Outline,
    Presets,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BottomDockTab {
    Diagnostics,
    Progress,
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

    center_tab: CenterTab,
    left_dock_open: bool,
    right_dock_open: bool,
    bottom_dock_open: bool,
    left_dock_tab: LeftDockTab,
    bottom_dock_tab: BottomDockTab,
    split_raw_preview: bool,
    theme_mode: ZedThemeMode,
    ui_density: UiDensity,
    cmd_palette: CommandPaletteState,
    live_output_lines: Vec<String>,
    full_log_text: String,
    log_index: log_index::FileLogIndex,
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
            (
                "No CUDA FP64 device detected (CPU Reference active)".into(),
                None,
            )
        };

        Self {
            job_stem: starter.stem.to_string(),
            work_dir: prefs.output_path.clone(),
            gjf_text: starter.gjf.to_string(),
            editor_mode: EditorViewMode::StructuredRoute,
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
            center_tab: CenterTab::JobEditor,
            left_dock_open: true,
            right_dock_open: true,
            bottom_dock_open: true,
            left_dock_tab: LeftDockTab::ExplorerAndBatch,
            bottom_dock_tab: BottomDockTab::Diagnostics,
            split_raw_preview: true,
            theme_mode: ZedThemeMode::OneDark,
            ui_density: UiDensity::Standard,
            cmd_palette: CommandPaletteState::default(),
            live_output_lines: vec![
                "OpenQC Workbench Ready (Zed Design Language + Structured Input + GPU FP64 + 3D + ML-Opt).".into(),
                "Press Ctrl+Shift+P for Command Palette, Ctrl+B/J/\\ for Docks, or F1 for Tutorials.".into(),
            ],
            full_log_text: String::new(),
            log_index: log_index::FileLogIndex::default(),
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
                let block = first.custom_basis_section.as_deref().ok_or_else(|| {
                    "Gen/GenECP requires custom basis section after coordinates".to_string()
                })?;
                parse_gen_basis_and_ecp(
                    block,
                    &first.molecule,
                    first.basis_convention,
                    low != "gen",
                )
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
            input_parser::CalculationMethod::Dft {
                functional,
                unrestricted,
            } => {
                if unrestricted {
                    "UKS-DFT"
                } else {
                    functional.name()
                }
            }
            input_parser::CalculationMethod::Tddft { tda, .. } => {
                if tda {
                    "TD-DFT (TDA)"
                } else {
                    "TD-DFT (RPA)"
                }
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
            self.left_dock_open = true;
            self.left_dock_tab = LeftDockTab::ExplorerAndBatch;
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
        let expected_log = work_dir.join(format!("{stem}_{id}.log"));
        self.selected_log_path = Some(expected_log);
        self.log_index.reset();
        self.scf_trace.clear();
        self.scf_rms_trace.clear();
        self.stage_banner = "Initializing Compute Backend...".into();
        self.status_banner = format!("Processing Job #{id} ({stem})...");
        self.center_tab = CenterTab::OutputLog;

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
                        matches!(
                            req,
                            compute_backend::BackendRequest::Cuda
                                | compute_backend::BackendRequest::CudaRequired
                        )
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
                    ProgressEvent::Progress(p) => {
                        let _ = tx.send(WorkerMessage::StreamLine {
                            line: p.message,
                            scf_energy_ha: None,
                            rms_dp: None,
                            stage: Some(if let Some(f) = p.fraction {
                                format!("{} ({:.0}%)", p.stage, f * 100.0)
                            } else {
                                p.stage
                            }),
                        });
                    }
                    ProgressEvent::Counters(c) => {
                        let _ = tx.send(WorkerMessage::StreamLine {
                            line: format!(
                                "  [Counters] Opt={} | SCF={}/{} (cum={}) | Elapsed={:.1}s",
                                c.opt_step,
                                c.scf_cycle,
                                c.max_scf_cycles.unwrap_or(0),
                                c.cumulative_scf_cycles,
                                c.elapsed_secs
                            ),
                            scf_energy_ha: None,
                            rms_dp: None,
                            stage: None,
                        });
                    }
                };

                fs::create_dir_all(&work_dir).map_err(|e| e.to_string())?;
                let gjf_out = work_dir.join(format!("{stem}_{id}.gjf"));
                let _ = fs::write(&gjf_out, &gjf_text);
                let log_path = work_dir.join(format!("{stem}_{id}.log"));
                let pre_ochk = work_dir.join(format!("{stem}_{id}.ochk"));
                let pre_fchk = work_dir.join(format!("{stem}_{id}.fchk"));
                let exec_opts = job_runner::ExecutionOptions {
                    log_path: Some(log_path.clone()),
                    ochk_path: Some(pre_ochk),
                    fchk_path: Some(pre_fchk),
                    echo_stdout: false,
                    job_id: Some(id),
                };

                let executed = job_runner::execute_multi_step_deck_with_options(
                    &steps,
                    start_step,
                    backend.as_ref(),
                    Some(&ctrl),
                    &exec_opts,
                    &mut on_progress,
                )
                .map_err(|e| e.to_string())?;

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
            self.status_banner = "Paused: click Resume to continue or Kill to stop.".into();
        }
    }

    fn pause_next_link(&mut self) {
        if let Some(ctrl) = &self.active_ctrl {
            ctrl.pause_next_step.store(true, Ordering::SeqCst);
            self.status_banner =
                "Will pause cleanly at next Opt / --Link1-- step boundary...".into();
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
        quantum_types::request_global_cancel();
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
                    self.live_output_lines
                        .extend(executed.telemetry_lines.iter().cloned());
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
                        .push(format!("Error termination of OpenQC: {err}"));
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
        if ctx.input(|i| i.modifiers.ctrl && i.modifiers.shift && i.key_pressed(egui::Key::P)) {
            self.cmd_palette.open_palette();
            return;
        }
        if ctx.input(|i| i.modifiers.ctrl && !i.modifiers.shift && i.key_pressed(egui::Key::P)) {
            self.preferences.open = true;
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::B)) {
            self.left_dock_open = !self.left_dock_open;
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::J)) {
            self.bottom_dock_open = !self.bottom_dock_open;
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::Backslash)) {
            self.right_dock_open = !self.right_dock_open;
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::N)) {
            self.new_blank_job();
        }
        if ctx.input(|i| i.modifiers.ctrl && i.key_pressed(egui::Key::O)) {
            self.open_job_dialog();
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

    fn execute_palette_command(&mut self, cmd: PaletteCommand) {
        match cmd {
            PaletteCommand::NewJob => self.new_blank_job(),
            PaletteCommand::OpenJob => self.open_job_dialog(),
            PaletteCommand::SaveJob => {
                if let Some(p) = rfd::FileDialog::new()
                    .set_file_name(format!("{}.gjf", self.job_stem))
                    .save_file()
                    && fs::write(&p, &self.gjf_text).is_ok()
                {
                    self.status_banner = format!("Saved {}", p.display());
                }
            }
            PaletteCommand::RunJob => {
                if self.validate_current_deck().is_ok() {
                    self.enqueue_current_job(true);
                }
            }
            PaletteCommand::PauseJob => self.pause_active_job(),
            PaletteCommand::PauseNextLink => self.pause_next_link(),
            PaletteCommand::ResumeJob => self.resume_active_job(),
            PaletteCommand::KillJob => self.kill_active_job(),
            PaletteCommand::AddToBatch => self.enqueue_current_job(false),
            PaletteCommand::CheckRoute => match self.validate_current_deck() {
                Ok((_, msg)) => self.status_banner = format!("Check-Route OK: {msg}"),
                Err(e) => self.status_banner = format!("Check-Route Error: {e}"),
            },
            PaletteCommand::ToggleTheme => self.theme_mode = self.theme_mode.cycle(),
            PaletteCommand::ToggleLeftDock => self.left_dock_open = !self.left_dock_open,
            PaletteCommand::ToggleRightDock => self.right_dock_open = !self.right_dock_open,
            PaletteCommand::ToggleBottomDock => self.bottom_dock_open = !self.bottom_dock_open,
            PaletteCommand::FocusJobEditor => self.center_tab = CenterTab::JobEditor,
            PaletteCommand::FocusOutputLog => self.center_tab = CenterTab::OutputLog,
            PaletteCommand::FocusResults3D => self.center_tab = CenterTab::Results3D,
            PaletteCommand::FocusConvergence => self.center_tab = CenterTab::ConvergencePlot,
            PaletteCommand::FocusExports => self.center_tab = CenterTab::ExportsAndCubes,
            PaletteCommand::FocusBackends => self.center_tab = CenterTab::HardwareBackends,
            PaletteCommand::OpenUtility(tab) => {
                self.utilities.tab = tab;
                self.utilities.open = true;
            }
            PaletteCommand::OpenPreferences => self.preferences.open = true,
            PaletteCommand::OpenTutorials => self.help.drawer_open = true,
            PaletteCommand::OpenWorkbench => self.launch_molecular_workbench(),
            PaletteCommand::RunGpuBenchmark => {
                self.center_tab = CenterTab::HardwareBackends;
                self.run_inline_benchmark();
            }
            PaletteCommand::LoadSample(idx) => {
                if let Some(sample) = SAMPLE_DECKS.get(idx) {
                    self.load_sample_deck(sample.stem, sample.gjf);
                }
            }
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
        self.editor_mode = EditorViewMode::StructuredRoute;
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
                let stem = p
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("batch")
                    .to_string();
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
        self.left_dock_open = true;
        self.left_dock_tab = LeftDockTab::ExplorerAndBatch;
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
            dir.join("../../../OpenQB/target/release").join(name),
            dir.join("../../../OpenQB/target/debug").join(name),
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
        self.render_zed_app(ui);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gui_state_validates_deck_enqueues_batch_and_updates_routes() {
        let mut app = OpenQcGuiApp::new();
        let (n_bas, summary) = app
            .validate_current_deck()
            .expect("default deck must validate");
        assert_eq!(n_bas, 19);
        assert!(summary.contains("B3LYP"));

        app.route_builder.method = "TD-DFT (RPA)";
        app.route_builder.job_kind = "SP";
        app.route_builder.solvation = "CPCM";
        app.gjf_text = app.route_builder.apply_to_gjf(&app.gjf_text);
        app.sync_step_forms_from_gjf();
        let (_, td_summary) = app
            .validate_current_deck()
            .expect("updated TD-DFT+CPCM deck must validate");
        assert!(td_summary.contains("TD-DFT (RPA)"));

        // Verify multi-step --Link1-- sample deck parses & splits into 2 structured steps
        let link1 = SAMPLE_DECKS[1];
        app.load_sample_deck(link1.stem, link1.gjf);
        assert_eq!(app.step_forms.len(), 2);
        let (_, ml_summary) = app
            .validate_current_deck()
            .expect("ML --Link1-- deck must validate");
        assert!(ml_summary.contains("Opt=ML"));

        app.enqueue_current_job(false);
        assert_eq!(app.batch_queue.len(), 1);
        assert_eq!(app.batch_queue[0].status, BatchStatus::Pending);

        app.gjf_text = "# BadMethod/STO-3G\n\nbad\n\n0 1\nH 0 0 0\n\n".into();
        assert!(app.validate_current_deck().is_err());
    }
}
