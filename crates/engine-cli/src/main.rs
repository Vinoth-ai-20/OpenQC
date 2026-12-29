//! `openqc` command-line executable and JSON-RPC 2.0 stdio server.

mod probe;
mod rpc;

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use compute_backend::{
    BackendRequest, ComputeBackend, CpuReferenceBackend, CudaComputeBackend,
    create_compute_backend, discover_all_capabilities, probe_cuda_devices,
};
use input_parser::parse_multi_step_gjf;
use job_runner::{
    ProgressEvent, parse_backend_request, parse_cube_kind, parse_grid_quality,
    write_executed_artifacts,
};
use linear_algebra::Matrix64;
use output_writer::{NativeCheckpoint, evaluate_and_write_cube_with_spin};
use quantum_types::{EngineError, Result};

#[cfg(target_os = "windows")]
fn install_cancel_signal_handler() {
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn SetConsoleCtrlHandler(
            handler_routine: Option<unsafe extern "system" fn(u32) -> i32>,
            add: i32,
        ) -> i32;
    }
    unsafe extern "system" fn handler(_ctrl_type: u32) -> i32 {
        quantum_types::request_global_cancel();
        1
    }
    unsafe {
        let _ = SetConsoleCtrlHandler(Some(handler), 1);
    }
}

#[cfg(unix)]
fn install_cancel_signal_handler() {
    unsafe extern "C" {
        fn signal(sig: i32, handler: unsafe extern "C" fn(i32)) -> usize;
    }
    unsafe extern "C" fn handler(_sig: i32) {
        quantum_types::request_global_cancel();
    }
    unsafe {
        let _ = signal(2, handler); // SIGINT
        let _ = signal(15, handler); // SIGTERM
    }
}

#[cfg(not(any(target_os = "windows", unix)))]
fn install_cancel_signal_handler() {}

fn main() -> ExitCode {
    install_cancel_signal_handler();
    let args: Vec<String> = env::args().skip(1).collect();
    match dispatch(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("Error termination of OpenQC: {err}");
            ExitCode::FAILURE
        }
    }
}

fn dispatch(args: &[String]) -> Result<()> {
    if args.is_empty() || args[0] == "--help" || args[0] == "-h" {
        print_usage();
        return Ok(());
    }
    if args[0] == "--version" || args[0] == "-V" {
        println!(
            "openqc {} (git {})",
            env!("CARGO_PKG_VERSION"),
            env!("OPENQC_GIT_HASH")
        );
        return Ok(());
    }
    if args[0] == "--runtime-probe" {
        probe::run_runtime_probe();
        return Ok(());
    }
    if args[0] == "--bench-timers" {
        const N: usize = 500_000;
        quantum_types::stage_timers::reset();
        let t0 = Instant::now();
        for _ in 0..N {
            let _g = quantum_types::stage_timers::scope(
                quantum_types::stage_timers::Stage::XcEvaluation,
            );
            std::hint::black_box(&_g);
        }
        let elapsed_ns = t0.elapsed().as_nanos() as f64;
        let ns_per_call = elapsed_ns / (N as f64);
        println!(
            "{}",
            serde_json::json!({
                "iterations": N,
                "elapsed_ns": elapsed_ns,
                "ns_per_call": ns_per_call,
            })
        );
        return Ok(());
    }
    match args[0].as_str() {
        "--rpc" => rpc::run_rpc_server(),
        "capabilities" => cmd_capabilities(&args[1..]),
        "--capabilities" => cmd_capabilities(&["--json".to_string()]),
        "basis-info" => cmd_basis_info(&args[1..]),
        "dispersion-info" => cmd_dispersion_info(&args[1..]),
        "benchmark" => cmd_benchmark(&args[1..]),
        "cost-estimate" => cmd_cost_estimate(&args[1..]),
        "check" => cmd_check(&args[1..]),
        "run" => cmd_run(&args[1..]),
        "cube" => cmd_cube(&args[1..]),
        other => Err(EngineError::UnsupportedFeature(format!(
            "unknown subcommand '{other}' (expected: run, check, cube, capabilities, benchmark, --rpc)"
        ))),
    }
}

fn cmd_basis_info(args: &[String]) -> Result<()> {
    let name = args.first().ok_or_else(|| {
        EngineError::InvalidGeometry(
            "missing basis name (e.g. `openqc basis-info def2-TZVP`)".into(),
        )
    })?;
    let summary = basis_sets::builtin_basis_summary(name)?;
    println!("{summary}");
    Ok(())
}

fn cmd_dispersion_info(args: &[String]) -> Result<()> {
    use dispersion::DispersionBackend;
    let probe_funcs = args.iter().any(|a| a == "--functionals");
    match dispersion::SDftd3Backend::try_load() {
        Ok(backend) => {
            println!("s-dftd3 status: FOUND");
            println!(
                "Library path: {}",
                backend.library_path().unwrap_or("unknown")
            );
            println!("Library version: {}", backend.library_version());
            let nums = [8, 1, 1];
            let pos = [
                [0.0, 0.0, 0.22166],
                [0.0, 1.4309, -0.8866],
                [0.0, -1.4309, -0.8866],
            ];
            let out = backend.energy_and_gradient(
                &nums,
                &pos,
                "b3lyp",
                dispersion::DampingScheme::RationalBj,
            )?;
            println!(
                "Self-test (H2O B3LYP-D3(BJ)): E(disp) = {:.12} Eh",
                out.energy_ha
            );
            if probe_funcs {
                println!("\n| Functional | D3(BJ) | D3(0) | D3(BJ)-ATM |");
                println!("|---|---|---|---|");
                for &f in dispersion::OPENQC_FUNCTIONALS {
                    let ok_for = |d| {
                        dispersion::map_functional_for_sdftd3(f, d).is_ok_and(|key| {
                            backend.energy_and_gradient(&nums, &pos, key, d).is_ok()
                        })
                    };
                    let bj = if ok_for(dispersion::DampingScheme::RationalBj) {
                        "yes"
                    } else {
                        "no"
                    };
                    let z0 = if ok_for(dispersion::DampingScheme::Zero) {
                        "yes"
                    } else {
                        "no"
                    };
                    let atm = if ok_for(dispersion::DampingScheme::RationalBjAtm) {
                        "yes"
                    } else {
                        "no"
                    };
                    println!("| `{f}` | {bj} | {z0} | {atm} |");
                }
            }
            Ok(())
        }
        Err(err) => {
            println!("s-dftd3 status: NOT FOUND");
            println!("{err}");
            println!("Search order candidates:");
            for c in dispersion::library_search_candidates() {
                println!("  - {c}");
            }
            Ok(())
        }
    }
}

fn cmd_cost_estimate(args: &[String]) -> Result<()> {
    let mut telemetry_path: Option<PathBuf> = None;
    let mut prices_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--prices" => {
                i += 1;
                prices_path = Some(PathBuf::from(require_arg(args, i, "--prices")?));
            }
            flag if flag.starts_with('-') => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown flag '{flag}'"
                )));
            }
            path => {
                telemetry_path = Some(PathBuf::from(path));
            }
        }
        i += 1;
    }
    let tp = telemetry_path
        .ok_or_else(|| EngineError::InvalidGeometry("missing <telemetry.json> path".into()))?;
    let pp = prices_path
        .ok_or_else(|| EngineError::InvalidGeometry("missing --prices <prices.toml>".into()))?;
    let t_text = fs::read_to_string(&tp)
        .map_err(|e| EngineError::Io(format!("read {}: {e}", tp.display())))?;
    let p_text = fs::read_to_string(&pp)
        .map_err(|e| EngineError::Io(format!("read {}: {e}", pp.display())))?;
    let t_json: serde_json::Value =
        serde_json::from_str(&t_text).map_err(|e| EngineError::Io(e.to_string()))?;
    let prices =
        job_runner::cost::parse_prices_toml(&p_text).map_err(EngineError::InvalidGeometry)?;
    let est = job_runner::cost::estimate_cost(&t_json, &prices);
    println!(
        "{}",
        serde_json::to_string_pretty(&est).map_err(|e| EngineError::Io(e.to_string()))?
    );
    Ok(())
}

fn cmd_check(args: &[String]) -> Result<()> {
    let input_path = args.first().ok_or_else(|| {
        EngineError::UnsupportedFeature("missing <input.gjf> path for 'check'".into())
    })?;
    let txt = fs::read_to_string(input_path)
        .map_err(|e| EngineError::Io(format!("failed to read '{input_path}': {e}")))?;
    let steps = parse_multi_step_gjf(&txt)?;
    let summary = serde_json::json!({
        "ok": true,
        "steps": steps.len(),
        "first_basis": steps[0].basis_name,
        "first_atoms": steps[0].molecule.atoms.len(),
    });
    println!("{summary}");
    Ok(())
}

fn print_usage() {
    println!(
        "OpenQC v{}\n\n\
         Usage:\n\
           openqc run <input.gjf> [--backend auto|cpu|cuda|cuda-required] [--log <out.log>] [--fchk <out.fchk>] [--ochk <out.ochk>] [--json]\n\
           openqc cube --ochk <in.ochk> --kind <density|spin|esp|mo=N|homo|lumo> --out <out.cub> [--grid coarse|medium|fine]\n\
           openqc capabilities [--json]\n\
           openqc benchmark [--size 512]\n\
           openqc --rpc",
        env!("CARGO_PKG_VERSION")
    );
}

fn cmd_capabilities(args: &[String]) -> Result<()> {
    let backend = CpuReferenceBackend::detect();
    let caps = backend.capabilities();
    let all_caps = discover_all_capabilities();
    if args.iter().any(|a| a == "--json") {
        let info = serde_json::json!({
            "engine": "OpenQC",
            "version": env!("CARGO_PKG_VERSION"),
            "protocol_version": "1.0",
            "methods": ["RHF", "UHF", "ROHF", "HF", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "TPSS", "M06-2X", "wB97X-D", "MP2", "UMP2", "CCSD", "CCSD(T)", "CASSCF", "CIS", "TD-DFT"],
            "features": ["SP", "Force", "Opt", "Opt=TS", "Opt=QST2", "Opt=QST3", "ModRedundant", "Scan", "IRC", "Freq", "Freq=Raman", "Freq=Anharmonic", "NMR", "Pop=CHELPG", "Pop=MK", "Pop=NBO", "CPCM", "IEFPCM", "COSMO", "SMD", "ECP", "GenECP"],
            "nmr_status": {
                "hf_giao": "experimental_pending_promotion",
                "dft_giao_lda_gga_hybrid": "experimental",
                "dft_giao_supported_functionals": ["SVWN5", "PBE", "BLYP", "B3LYP", "PBE0"],
                "dft_giao_unsupported_functionals": ["TPSS", "M06-2X", "wB97X-D"],
                "open_shell_nmr": "unsupported",
            },
            "basis_sets": ["STO-3G", "3-21G", "6-31G", "6-31G(d)", "def2-SVP", "LANL2DZ", "Gen", "GenECP"],
            "backend": caps,
            "available_backends": all_caps,
        });
        println!("{}", serde_json::to_string_pretty(&info).unwrap());
    } else {
        for c in &all_caps {
            println!(
                "Backend {:?}: {} | Threads: {} | FP64: {} | VRAM(MiB): {}",
                c.backend,
                c.device_name,
                c.logical_threads,
                c.supports_fp64,
                c.vram_bytes
                    .map_or_else(|| "N/A".into(), |b| (b / (1024 * 1024)).to_string())
            );
        }
    }
    Ok(())
}

fn cmd_benchmark(args: &[String]) -> Result<()> {
    let mut n = 512usize;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--size" {
            i += 1;
            n = require_arg(args, i, "--size")?
                .parse()
                .map_err(|_| EngineError::InvalidGeometry("invalid --size integer".into()))?;
        }
        i += 1;
    }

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
    let c_cpu = cpu.matmul(&a, &b)?;
    let cpu_ms = t0.elapsed().as_secs_f64() * 1000.0;
    println!(
        "CPU ({}) FP64 DGEMM ({n}x{n}): {cpu_ms:.2} ms",
        cpu.capabilities().device_name
    );

    if probe_cuda_devices().is_empty() {
        println!("CUDA GPU: not detected on this host.");
    } else {
        let cuda = CudaComputeBackend::new(0)?;
        let _ = cuda.matmul(&a, &b)?;
        let t1 = Instant::now();
        let c_gpu = cuda.matmul(&a, &b)?;
        let gpu_ms = t1.elapsed().as_secs_f64() * 1000.0;

        let mut max_err = 0.0_f64;
        for r in 0..n {
            for c in 0..n {
                max_err = max_err.max((c_cpu.get(r, c) - c_gpu.get(r, c)).abs());
            }
        }
        println!(
            "CUDA ({}) FP64 DGEMM ({n}x{n}): {gpu_ms:.2} ms | max|C_gpu - C_cpu| = {max_err:.3e}",
            cuda.capabilities().device_name
        );
    }
    Ok(())
}

fn cmd_run(args: &[String]) -> Result<()> {
    let mut input_path: Option<PathBuf> = None;
    let mut log_path: Option<PathBuf> = None;
    let mut fchk_path: Option<PathBuf> = None;
    let mut ochk_path: Option<PathBuf> = None;
    let mut export_grid_path: Option<PathBuf> = None;
    let mut export_xc_grid_path: Option<PathBuf> = None;
    let mut export_ecp_diag_path: Option<PathBuf> = None;
    let mut export_cavity_path: Option<PathBuf> = None;
    let mut ecp_channels_mode: Option<String> = None;
    let mut timings_json_path: Option<PathBuf> = None;
    let mut json_out = false;
    let mut backend_req = BackendRequest::Auto;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--backend" => {
                i += 1;
                backend_req = parse_backend_request(require_arg(args, i, "--backend")?)?;
            }
            "--log" => {
                i += 1;
                log_path = Some(PathBuf::from(require_arg(args, i, "--log")?));
            }
            "--fchk" => {
                i += 1;
                fchk_path = Some(PathBuf::from(require_arg(args, i, "--fchk")?));
            }
            "--ochk" => {
                i += 1;
                ochk_path = Some(PathBuf::from(require_arg(args, i, "--ochk")?));
            }
            "--export-grid" => {
                i += 1;
                export_grid_path = Some(PathBuf::from(require_arg(args, i, "--export-grid")?));
            }
            "--export-cavity" => {
                i += 1;
                export_cavity_path = Some(PathBuf::from(require_arg(args, i, "--export-cavity")?));
            }
            "--export-xc-grid" => {
                i += 1;
                export_xc_grid_path =
                    Some(PathBuf::from(require_arg(args, i, "--export-xc-grid")?));
            }
            "--export-ecp-diag" => {
                i += 1;
                export_ecp_diag_path =
                    Some(PathBuf::from(require_arg(args, i, "--export-ecp-diag")?));
            }
            "--ecp-channels" => {
                i += 1;
                ecp_channels_mode = Some(require_arg(args, i, "--ecp-channels")?.to_string());
            }
            "--timings-json" => {
                i += 1;
                timings_json_path = Some(PathBuf::from(require_arg(args, i, "--timings-json")?));
            }
            "--json" => json_out = true,
            flag if flag.starts_with('-') => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown flag '{flag}'"
                )));
            }
            path => {
                if input_path.is_some() {
                    return Err(EngineError::UnsupportedFeature(
                        "multiple input files specified".into(),
                    ));
                }
                input_path = Some(PathBuf::from(path));
            }
        }
        i += 1;
    }

    let in_path = input_path
        .ok_or_else(|| EngineError::InvalidGeometry("missing input .gjf/.com file path".into()))?;
    let raw = fs::read_to_string(&in_path)
        .map_err(|e| EngineError::Io(format!("failed to read {}: {e}", in_path.display())))?;

    let steps = parse_multi_step_gjf(&raw)?;
    if let Some(grid_path) = export_grid_path {
        let json = job_runner::export_dft_grid_json(&steps[0]);
        fs::write(&grid_path, json).map_err(|e| {
            EngineError::Io(format!("failed to write grid {}: {e}", grid_path.display()))
        })?;
        return Ok(());
    }
    if let Some(cav_path) = export_cavity_path {
        let json = job_runner::export_cavity_json(&steps[0])?;
        fs::write(&cav_path, json).map_err(|e| {
            EngineError::Io(format!(
                "failed to write cavity {}: {e}",
                cav_path.display()
            ))
        })?;
        return Ok(());
    }
    if let Some(ecp_diag_path) = export_ecp_diag_path {
        let filter_vec: Option<Vec<i32>> = match ecp_channels_mode.as_deref() {
            None | Some("all") => None,
            Some("local") => Some(vec![-1]),
            Some("local_s") => Some(vec![-1, 0]),
            Some("local_sp") => Some(vec![-1, 0, 1]),
            Some(other) => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown --ecp-channels value '{other}' (expected all|local|local_s|local_sp)"
                )));
            }
        };
        let json =
            job_runner::export_ecp_diag_json_with_channels(&steps[0], filter_vec.as_deref())?;
        fs::write(&ecp_diag_path, json).map_err(|e| {
            EngineError::Io(format!(
                "failed to write ECP diag {}: {e}",
                ecp_diag_path.display()
            ))
        })?;
        return Ok(());
    }
    let effective_req = if backend_req == BackendRequest::Cuda
        && !steps.is_empty()
        && steps.iter().all(|s| {
            matches!(
                s.method,
                input_parser::CalculationMethod::Dft { .. }
                    | input_parser::CalculationMethod::Tddft { .. }
            )
        }) {
        eprintln!(
            "Note: --backend cuda requested, but no stage in this DFT job uses the GPU; skipping CUDA initialization and running on CPU."
        );
        BackendRequest::Cpu
    } else {
        backend_req
    };
    let backend = create_compute_backend(effective_req)?;
    if let Some(xc_grid_path) = export_xc_grid_path {
        let json = job_runner::export_dft_xc_grid_json(&steps[0], &*backend)?;
        fs::write(&xc_grid_path, json).map_err(|e| {
            EngineError::Io(format!(
                "failed to write XC grid {}: {e}",
                xc_grid_path.display()
            ))
        })?;
        return Ok(());
    }

    let stem = in_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("openqc");
    let parent = in_path.parent().unwrap_or_else(|| Path::new("."));
    let resolved_log = log_path.unwrap_or_else(|| parent.join(format!("{stem}.log")));

    let echo_stdout = std::env::var_os("KUBERNETES_SERVICE_HOST").is_some()
        || std::env::var_os("OPENQC_ECHO_STDOUT").is_some();
    let exec_opts = job_runner::ExecutionOptions {
        log_path: Some(resolved_log.clone()),
        ochk_path: ochk_path.clone(),
        fchk_path: fchk_path.clone(),
        echo_stdout,
        job_id: None,
    };
    let mut noop_progress = |_: ProgressEvent<'_>| {};
    let executed = job_runner::execute_multi_step_deck_with_options(
        &steps,
        0,
        backend.as_ref(),
        None,
        &exec_opts,
        &mut noop_progress,
    )?;
    write_executed_artifacts(
        &resolved_log,
        fchk_path.as_deref(),
        ochk_path.as_deref(),
        &executed,
    )?;

    if let Some(tpath) = timings_json_path {
        let snap = job_runner::latest_stage_timings()
            .ok_or_else(|| EngineError::Io("no stage timings recorded".into()))?;
        let tjson =
            serde_json::to_string_pretty(&snap).map_err(|e| EngineError::Io(e.to_string()))?;
        fs::write(&tpath, tjson).map_err(|e| {
            EngineError::Io(format!("failed to write timings {}: {e}", tpath.display()))
        })?;
    }

    if json_out {
        println!(
            "{}",
            serde_json::to_string_pretty(&executed.json_payload)
                .map_err(|e| EngineError::Io(e.to_string()))?
        );
    } else {
        println!("{} -> {}", executed.summary_line, resolved_log.display());
    }
    Ok(())
}

fn cmd_cube(args: &[String]) -> Result<()> {
    let mut ochk_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut kind_str = "density".to_string();
    let mut quality_str = "medium".to_string();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--ochk" => {
                i += 1;
                ochk_path = Some(PathBuf::from(require_arg(args, i, "--ochk")?));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(require_arg(args, i, "--out")?));
            }
            "--kind" => {
                i += 1;
                kind_str = require_arg(args, i, "--kind")?.to_string();
            }
            "--grid" => {
                i += 1;
                quality_str = require_arg(args, i, "--grid")?.to_string();
            }
            other => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown flag '{other}'"
                )));
            }
        }
        i += 1;
    }

    let chk = NativeCheckpoint::load_from_file(
        &ochk_path.ok_or_else(|| EngineError::InvalidGeometry("missing --ochk <file>".into()))?,
    )?;
    let out =
        out_path.ok_or_else(|| EngineError::InvalidGeometry("missing --out <file>".into()))?;
    let kind = parse_cube_kind(&kind_str, chk.rhf.n_occ)?;
    let quality = parse_grid_quality(&quality_str)?;

    let (dims, integral) = evaluate_and_write_cube_with_spin(
        &out,
        &chk.molecule,
        &chk.basis,
        &chk.rhf,
        chk.spin_density_matrix.as_deref(),
        kind,
        quality,
    )?;
    println!(
        "Wrote {} ({}x{}x{}, integral={integral:.6})",
        out.display(),
        dims[0],
        dims[1],
        dims[2]
    );
    Ok(())
}

fn require_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str> {
    args.get(idx)
        .map(String::as_str)
        .ok_or_else(|| EngineError::InvalidGeometry(format!("missing value after {flag}")))
}
