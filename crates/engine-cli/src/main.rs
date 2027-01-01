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
    write_executed_artifacts_with_schema,
};
use linear_algebra::Matrix64;
use output_writer::{NativeCheckpoint, evaluate_and_write_cube_with_spin, write_molden_file};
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

fn resolve_subcommand(cmd: &str) -> (&str, Option<&'static str>) {
    match cmd {
        "--capabilities" => (
            "capabilities-json",
            Some(
                "Warning: '--capabilities' is deprecated; use 'openqc capabilities --json' (removed in 0.4.0)",
            ),
        ),
        "caps" => (
            "capabilities",
            Some("Warning: 'caps' is deprecated; use 'openqc capabilities' (removed in 0.4.0)"),
        ),
        "est" => (
            "estimate",
            Some("Warning: 'est' is deprecated; use 'openqc estimate' (removed in 0.4.0)"),
        ),
        "disp-info" => (
            "dispersion-info",
            Some(
                "Warning: 'disp-info' is deprecated; use 'openqc dispersion-info' (removed in 0.4.0)",
            ),
        ),
        "cost" => (
            "cost-estimate",
            Some("Warning: 'cost' is deprecated; use 'openqc cost-estimate' (removed in 0.4.0)"),
        ),
        other => (other, None),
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
    let (canonical, deprecation) = resolve_subcommand(args[0].as_str());
    if let Some(msg) = deprecation {
        eprintln!("{msg}");
    }
    match canonical {
        "--rpc" => rpc::run_rpc_server(),
        "capabilities" => cmd_capabilities(&args[1..]),
        "capabilities-json" => cmd_capabilities(&["--json".to_string()]),
        "basis-info" => cmd_basis_info(&args[1..]),
        "dispersion-info" => cmd_dispersion_info(&args[1..]),
        "libxc-info" => cmd_libxc_info(),
        "benchmark" => cmd_benchmark(&args[1..]),
        "estimate" => cmd_estimate(&args[1..]),
        "cost-estimate" => cmd_cost_estimate(&args[1..]),
        "check" => cmd_check(&args[1..]),
        "run" => cmd_run(&args[1..]),
        "cube" => cmd_cube(&args[1..]),
        other => Err(EngineError::UnsupportedFeature(format!(
            "unknown subcommand '{other}' (expected: run, estimate, check, cube, capabilities, basis-info, libxc-info, dispersion-info, cost-estimate, benchmark, --rpc)"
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

fn cmd_libxc_info() -> Result<()> {
    match dft_core::probe_libxc() {
        Some(info) => {
            println!("libxc status: FOUND");
            println!("Library path: {}", info.path);
            println!("Library version: {}", info.version);
            println!("Available functionals: {}", info.n_functionals);
            println!("Aliases:");
            for &(alias, terms) in dft_core::LIBXC_ALIASES {
                let parts: Vec<String> = terms.iter().map(|(n, _)| (*n).to_string()).collect();
                println!("  - {alias:10} -> {}", parts.join(" + "));
            }
            println!("Explicit syntax: libxc:<name> or libxc:<x>+<c>");
        }
        None => {
            println!("libxc status: NOT FOUND");
            println!(
                "Install via conda-forge: `conda install -c conda-forge libxc-c` and set OPENQC_LIBXC_LIB"
            );
            println!("Search order candidates:");
            for c in dft_core::libxc_search_candidates() {
                println!("  - {c}");
            }
        }
    }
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
        }
        Err(err) => {
            println!("s-dftd3 status: NOT FOUND");
            println!("{err}");
            println!("Search order candidates:");
            for c in dispersion::library_search_candidates() {
                println!("  - {c}");
            }
        }
    }
    println!();
    match dispersion::Dftd4Backend::try_load() {
        Ok(d4) => {
            println!("dftd4 (D4) status: FOUND");
            println!("Library path: {}", d4.library_path());
            println!("Library version: {}", d4.library_version());
            let nums = [8, 1, 1];
            let pos = [
                [0.0, 0.0, 0.22166],
                [0.0, 1.4309, -0.8866],
                [0.0, -1.4309, -0.8866],
            ];
            let out =
                d4.energy_and_gradient(&nums, &pos, 0.0, "b3lyp", dispersion::D4Variant::D4Atm)?;
            println!(
                "Self-test (H2O B3LYP-D4-ATM): E(disp) = {:.12} Eh",
                out.energy_ha
            );
        }
        Err(err) => {
            println!("dftd4 (D4) status: NOT FOUND");
            println!("{err}");
            println!("Search order candidates:");
            for c in dispersion::d4_library_search_candidates() {
                println!("  - {c}");
            }
        }
    }
    Ok(())
}

fn cmd_estimate(args: &[String]) -> Result<()> {
    let mut input_path: Option<PathBuf> = None;
    let mut prices_path: Option<PathBuf> = None;
    let mut json_out = false;
    let mut run_cal = true;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--json" => json_out = true,
            "--no-cal" => run_cal = false,
            "--prices" => {
                i += 1;
                prices_path = Some(PathBuf::from(require_arg(args, i, "--prices")?));
            }
            flag if flag.starts_with('-') => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown flag '{flag}'"
                )));
            }
            path => input_path = Some(PathBuf::from(path)),
        }
        i += 1;
    }
    let ip = input_path
        .ok_or_else(|| EngineError::InvalidGeometry("missing <input.gjf> path".into()))?;
    let txt = fs::read_to_string(&ip)
        .map_err(|e| EngineError::Io(format!("read {}: {e}", ip.display())))?;
    let steps = parse_multi_step_gjf(&txt)?;
    let prices = match prices_path {
        Some(pp) => {
            let p_text = fs::read_to_string(&pp)
                .map_err(|e| EngineError::Io(format!("read {}: {e}", pp.display())))?;
            Some(
                job_runner::cost::parse_prices_toml(&p_text)
                    .map_err(EngineError::InvalidGeometry)?,
            )
        }
        None => None,
    };
    let backend = CpuReferenceBackend::detect();
    let budget = job_runner::RuntimeResourceBudget::from_deck_and_backend(&steps[0], &backend);
    let est = job_runner::estimator::estimate_job(&steps[0], &budget, run_cal, prices.as_ref())?;
    if json_out {
        println!(
            "{}",
            serde_json::to_string_pretty(&est).map_err(|e| EngineError::Io(e.to_string()))?
        );
    } else {
        print!("{}", job_runner::estimator::format_estimate_text(&est));
    }
    Ok(())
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
           openqc estimate <input.gjf> [--json] [--prices <prices.toml>] [--no-cal]\n\
           openqc cube --ochk <in.ochk> --kind <density|spin|esp|mo=N|homo|lumo> --out <out.cub> [--grid coarse|medium|fine]\n\
           openqc capabilities [--json]\n\
           openqc benchmark [--size 512]\n\
           openqc --rpc",
        env!("CARGO_PKG_VERSION")
    );
}

fn basis_element_range(name: &str) -> &'static str {
    match name {
        "STO-3G" => "H-I",
        "3-21G" => "H-Cs",
        "4-31G" => "H-Ne",
        "6-31G" => "H-Zn",
        "6-31G(d)" | "6-31G(d,p)" | "6-31+G(d)" | "6-31+G(d,p)" | "6-31++G(d,p)" | "6-311G"
        | "6-311G(d)" | "6-311G(d,p)" | "6-311+G(d,p)" | "6-311++G(d,p)" | "6-311G(2df,2pd)" => {
            "H-Kr"
        }
        "cc-pVDZ" | "aug-cc-pVDZ" | "cc-pVTZ" | "aug-cc-pVTZ" => "H-Kr",
        "def2-SVP" | "def2-SVPD" | "def2-TZVP" | "def2-TZVPP" | "def2-TZVPD" => "H-Rn",
        "LANL2DZ" => "H-Pu",
        _ => "unknown",
    }
}

fn build_capabilities_json() -> serde_json::Value {
    let backend = CpuReferenceBackend::detect();
    let caps = backend.capabilities();
    let all_caps = discover_all_capabilities();
    let sdftd3 = dispersion::probe_sdftd3();
    let sdftd4 = dispersion::probe_dftd4();
    let libxc_info = dft_core::probe_libxc();
    let exp_set: std::collections::BTreeSet<&str> =
        input_parser::EXPERIMENTAL_METHODS.iter().copied().collect();

    let basis_entries: Vec<serde_json::Value> = basis_sets::supported_builtin_bases()
        .iter()
        .map(|name| {
            serde_json::json!({
                "name": name,
                "element_range": basis_element_range(name),
            })
        })
        .collect();

    let aux_basis_entries: Vec<serde_json::Value> = basis_sets::supported_builtin_aux_bases()
        .iter()
        .map(|name| {
            serde_json::json!({
                "name": name,
                "role": basis_sets::builtin_aux_basis_role(name).unwrap_or("aux"),
                "element_range": "H-Kr",
            })
        })
        .collect();

    let functionals = serde_json::json!([
        { "name": "SVWN5", "source": "builtin", "family": "LDA", "hf_exchange_fraction": 0.0 },
        { "name": "PBE", "source": "builtin", "family": "GGA", "hf_exchange_fraction": 0.0 },
        { "name": "BLYP", "source": "builtin", "family": "GGA", "hf_exchange_fraction": 0.0 },
        { "name": "B3LYP", "source": "builtin", "family": "Hybrid GGA", "hf_exchange_fraction": 0.20 },
        { "name": "PBE0", "source": "builtin", "family": "Hybrid GGA", "hf_exchange_fraction": 0.25 },
        { "name": "TPSS", "source": "builtin", "family": "Meta-GGA", "hf_exchange_fraction": 0.0 },
        { "name": "M06-2X", "source": "builtin", "family": "Hybrid Meta-GGA", "hf_exchange_fraction": 0.54 },
        { "name": "wB97X-D", "source": "builtin", "family": "RSH GGA (XC only)", "hf_exchange_fraction": 0.222036 },
    ]);

    let mut features = vec![
        serde_json::json!({ "name": "SP", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "Force", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "Opt", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "Freq", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "CPCM", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "IEFPCM", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "COSMO", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "D3BJ", "status": "validated", "guard_reason": if sdftd3.is_some() { serde_json::Value::Null } else { serde_json::json!("s-dftd3 shared library not found") } }),
        serde_json::json!({ "name": "Density fitting (RI-J/RI-JK/RI-MP2)", "status": "validated", "guard_reason": null }),
        serde_json::json!({ "name": "CCSD(T)", "status": "validated", "guard_reason": "closed-shell RHF CCSD(T) validated (H2O, N2 / 6-31G(d))" }),
        serde_json::json!({ "name": "CASSCF", "status": "validated", "guard_reason": "H2O CASSCF(4,4) and singlet CH2 CASSCF(6,6) / 6-31G(d) validated" }),
        serde_json::json!({ "name": "CIS / TD-DFT (singlets)", "status": "validated", "guard_reason": "10/10 singlet excitation-energy rows validated (H2O, CH2O / def2-SVP); triplets pending" }),
        serde_json::json!({ "name": "HF GIAO NMR", "status": "validated", "guard_reason": serde_json::Value::Null }),
        serde_json::json!({ "name": "DFT GIAO NMR", "status": "validated", "guard_reason": "34/34 closed-shell rows validated (SVWN5, PBE, BLYP, B3LYP, PBE0)" }),
        serde_json::json!({ "name": "DFT NMR (meta-GGA / RSH)", "status": "unsupported", "guard_reason": "TPSS, M06-2X, and wB97X-D GIAO NMR are not implemented" }),
        serde_json::json!({ "name": "Open-shell NMR", "status": "unsupported", "guard_reason": "UHF, ROHF, and UKS NMR are not implemented" }),
        serde_json::json!({ "name": "SCRF + NMR", "status": "experimental", "guard_reason": "uses solvated SCF orbitals/Fock (experimental; PySCF parity pending)" }),
        serde_json::json!({ "name": "SMD gradients", "status": "unsupported", "guard_reason": "analytic electrostatic PCM nuclear derivatives not implemented" }),
        serde_json::json!({ "name": "D4", "status": "validated", "guard_reason": if sdftd4.is_some() { serde_json::Value::Null } else { serde_json::json!("dftd4 shared library not found (set OPENQC_DFTD4_LIB)") } }),
    ];
    for exp in &exp_set {
        features.push(serde_json::json!({
            "name": exp,
            "status": "experimental",
            "guard_reason": "in EXPERIMENTAL_METHODS pending full external validation"
        }));
    }

    let optional_libraries = serde_json::json!({
        "s-dftd3": match sdftd3 {
            Some(info) => serde_json::json!({
                "status": "available",
                "license": "LGPL-3.0-or-later",
                "version": info.version,
                "path": info.path,
            }),
            None => serde_json::json!({
                "status": "missing",
                "license": "LGPL-3.0-or-later",
                "env_var": "OPENQC_DFTD3_LIB",
            }),
        },
        "libxc": match libxc_info {
            Some(info) => serde_json::json!({
                "status": "available",
                "license": "MPL-2.0",
                "version": info.version,
                "path": info.path,
                "n_functionals": info.n_functionals,
                "aliases": dft_core::LIBXC_ALIASES.iter().map(|(a, _)| *a).collect::<Vec<_>>(),
            }),
            None => serde_json::json!({
                "status": "missing",
                "license": "MPL-2.0",
                "env_var": "OPENQC_LIBXC_LIB",
            }),
        },
        "s-dftd4": match sdftd4 {
            Some(info) => serde_json::json!({
                "status": "available",
                "license": "LGPL-3.0-or-later",
                "version": info.version,
                "path": info.path,
            }),
            None => serde_json::json!({
                "status": "missing",
                "license": "LGPL-3.0-or-later",
                "env_var": "OPENQC_DFTD4_LIB",
            }),
        },
    });

    serde_json::json!({
        "engine": "OpenQC",
        "version": env!("CARGO_PKG_VERSION"),
        "protocol_version": "1.0",
        "schema_versions": {
            "capabilities_schema": 1,
            "results_schema": 2,
            "results_schema_supported": [1, 2],
            "protocol_version": "1.0",
        },
        "methods": ["RHF", "UHF", "ROHF", "HF", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "TPSS", "M06-2X", "wB97X-D", "MP2", "UMP2", "CCSD", "CCSD(T)", "CASSCF", "CIS", "TD-DFT"],
        "functionals": functionals,
        "basis_sets": basis_entries,
        "auxiliary_basis_sets": aux_basis_entries,
        "features": features,
        "optional_libraries": optional_libraries,
        "nmr_status": {
            "hf_giao": "validated",
            "dft_giao_lda_gga_hybrid": "validated",
            "dft_giao_validated_functionals": ["SVWN5", "PBE", "BLYP", "B3LYP", "PBE0"],
            "dft_giao_supported_functionals": ["SVWN5", "PBE", "BLYP", "B3LYP", "PBE0"],
            "dft_giao_unsupported_functionals": ["TPSS", "M06-2X", "wB97X-D"],
            "open_shell_nmr": "unsupported",
        },
        "backend": caps,
        "available_backends": all_caps,
    })
}

fn cmd_capabilities(args: &[String]) -> Result<()> {
    if args.iter().any(|a| a == "--json") {
        let info = build_capabilities_json();
        println!("{}", serde_json::to_string_pretty(&info).unwrap());
    } else {
        let all_caps = discover_all_capabilities();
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
    let mut do_diag = false;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--size" {
            i += 1;
            n = require_arg(args, i, "--size")?
                .parse()
                .map_err(|_| EngineError::InvalidGeometry("invalid --size integer".into()))?;
        } else if args[i] == "--diag" {
            do_diag = true;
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
    if do_diag {
        let mut sym = Matrix64::zeros(n, n);
        for r in 0..n {
            for c in r..n {
                let v = if r == c {
                    (r as f64) * 0.01 + 1.0
                } else {
                    (((r * 17 + c * 13) as f64) * 0.019).sin() * 0.01
                };
                sym.set(r, c, v);
                sym.set(c, r, v);
            }
        }
        let td = Instant::now();
        let _eig = cpu.symmetric_eigh(&sym)?;
        let diag_ms = td.elapsed().as_secs_f64() * 1000.0;
        println!(
            "CPU ({}) symmetric_eigh ({n}x{n}): {diag_ms:.2} ms",
            cpu.capabilities().device_name
        );
    }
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
    let mut molden_path: Option<PathBuf> = None;
    let mut cube_specs: Vec<(String, PathBuf)> = Vec::new();
    let mut export_grid_path: Option<PathBuf> = None;
    let mut export_xc_grid_path: Option<PathBuf> = None;
    let mut export_ecp_diag_path: Option<PathBuf> = None;
    let mut export_cavity_path: Option<PathBuf> = None;
    let mut ecp_channels_mode: Option<String> = None;
    let mut timings_json_path: Option<PathBuf> = None;
    let mut results_schema_override: Option<u32> = None;
    let mut qcschema_pair: Option<(PathBuf, PathBuf)> = None;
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
            "--molden" => {
                i += 1;
                molden_path = Some(PathBuf::from(require_arg(args, i, "--molden")?));
            }
            "--cube" => {
                i += 1;
                let spec = require_arg(args, i, "--cube <kind>:<path>")?;
                let (kind, path) = spec.split_once(':').ok_or_else(|| {
                    EngineError::InvalidGeometry(format!(
                        "invalid --cube '{spec}' (expected <density|spin|esp|homo|lumo|mo=N>:<path>)"
                    ))
                })?;
                cube_specs.push((kind.to_string(), PathBuf::from(path)));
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
            "--results-schema" => {
                i += 1;
                let s = require_arg(args, i, "--results-schema")?;
                let v = s.parse::<u32>().map_err(|_| {
                    EngineError::InvalidGeometry(format!(
                        "invalid --results-schema '{s}' (expected 1 or 2)"
                    ))
                })?;
                results_schema_override = Some(v);
            }
            "--qcschema" => {
                i += 1;
                let in_p = PathBuf::from(require_arg(args, i, "--qcschema")?);
                i += 1;
                let out_p = PathBuf::from(require_arg(args, i, "--qcschema <in.json> <out.json>")?);
                qcschema_pair = Some((in_p, out_p));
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

    if let Some((qc_in, qc_out)) = qcschema_pair {
        let raw_in = fs::read_to_string(&qc_in)
            .map_err(|e| EngineError::Io(format!("failed to read {}: {e}", qc_in.display())))?;
        let val_in: serde_json::Value = serde_json::from_str(&raw_in).map_err(|e| {
            EngineError::InvalidGeometry(format!("invalid JSON in {}: {e}", qc_in.display()))
        })?;
        let backend = create_compute_backend(backend_req)?;
        let result = job_runner::qcschema::execute_qcschema_input(&val_in, backend.as_ref());
        let out_txt =
            serde_json::to_string_pretty(&result).map_err(|e| EngineError::Io(e.to_string()))?;
        fs::write(&qc_out, out_txt)
            .map_err(|e| EngineError::Io(format!("failed to write {}: {e}", qc_out.display())))?;
        if result["success"].as_bool() == Some(true) {
            println!("QCSchema AtomicResult (success) -> {}", qc_out.display());
        } else {
            println!(
                "QCSchema AtomicResult (error: {}) -> {}",
                result["error"]["error_type"].as_str().unwrap_or("error"),
                qc_out.display()
            );
        }
        return Ok(());
    }

    let results_schema = job_runner::qcschema::resolve_results_schema(results_schema_override)?;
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
    write_executed_artifacts_with_schema(
        &resolved_log,
        fchk_path.as_deref(),
        ochk_path.as_deref(),
        &executed,
        results_schema,
    )?;
    if let Some(ref mp) = molden_path {
        let chk = executed.checkpoint.as_ref().ok_or_else(|| {
            EngineError::UnsupportedFeature(
                "--molden requires an SCF/DFT checkpoint from the job".into(),
            )
        })?;
        write_molden_file(mp, &chk.title, &chk.molecule, &chk.basis, &chk.rhf)?;
    }
    for (kind_str, cpath) in &cube_specs {
        let chk = executed.checkpoint.as_ref().ok_or_else(|| {
            EngineError::UnsupportedFeature(
                "--cube requires an SCF/DFT checkpoint from the job".into(),
            )
        })?;
        let kind = parse_cube_kind(kind_str, chk.rhf.n_occ)?;
        let quality = parse_grid_quality("medium")?;
        evaluate_and_write_cube_with_spin(
            cpath,
            &chk.molecule,
            &chk.basis,
            &chk.rhf,
            chk.spin_density_matrix.as_deref(),
            kind,
            quality,
        )?;
    }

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

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::build_capabilities_json;

    #[test]
    fn capabilities_json_matches_basis_sets_and_experimental_registry() {
        let caps = build_capabilities_json();
        assert_eq!(caps["engine"], "OpenQC");
        assert_eq!(caps["version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(caps["schema_versions"]["capabilities_schema"], 1);
        assert_eq!(caps["schema_versions"]["results_schema"], 2);
        assert!(caps["functionals"].as_array().is_some_and(|a| a.len() >= 8));
        assert!(caps["optional_libraries"]["s-dftd3"]["status"].is_string());
        assert!(caps["optional_libraries"]["libxc"]["status"].is_string());
        assert!(caps["optional_libraries"]["s-dftd4"]["status"].is_string());
        assert_eq!(caps["nmr_status"]["hf_giao"], "validated");
        assert_eq!(caps["nmr_status"]["dft_giao_lda_gga_hybrid"], "validated");

        let basis_names: BTreeSet<&str> = caps["basis_sets"]
            .as_array()
            .expect("basis_sets array")
            .iter()
            .map(|e| e["name"].as_str().expect("basis name"))
            .collect();
        for &b in basis_sets::supported_builtin_bases() {
            assert!(
                basis_names.contains(b),
                "basis '{b}' missing from capabilities JSON"
            );
        }

        let exp_features: BTreeSet<&str> = caps["features"]
            .as_array()
            .expect("features array")
            .iter()
            .filter(|f| f["status"] == "experimental")
            .map(|f| f["name"].as_str().expect("feature name"))
            .collect();
        for &exp in input_parser::EXPERIMENTAL_METHODS {
            assert!(
                exp_features.contains(exp),
                "EXPERIMENTAL_METHODS entry '{exp}' missing from capabilities JSON"
            );
        }
    }

    #[test]
    fn cli_subcommand_aliases_resolve_with_deprecation_warnings() {
        use super::resolve_subcommand;
        for &canon in &[
            "run",
            "estimate",
            "check",
            "cube",
            "capabilities",
            "basis-info",
            "libxc-info",
            "dispersion-info",
            "cost-estimate",
            "benchmark",
            "--rpc",
        ] {
            assert_eq!(resolve_subcommand(canon), (canon, None));
        }
        for &(alias, target) in &[
            ("--capabilities", "capabilities-json"),
            ("caps", "capabilities"),
            ("est", "estimate"),
            ("disp-info", "dispersion-info"),
            ("cost", "cost-estimate"),
        ] {
            let (resolved, warn) = resolve_subcommand(alias);
            assert_eq!(resolved, target, "alias {alias}");
            assert!(
                warn.is_some_and(|w| w.contains("deprecated")),
                "expected deprecation warning for alias {alias}"
            );
        }
    }
}
