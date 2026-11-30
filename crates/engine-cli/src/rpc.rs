//! Line-delimited JSON-RPC 2.0 server over `stdin`/`stdout` for Molecular-Workbench integration.

use std::collections::HashMap;
use std::fs;
use std::io::{self, BufRead, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::load_builtin_basis;
use compute_backend::{BackendRequest, create_compute_backend, discover_all_capabilities};
use input_parser::parse_gjf;
use output_writer::{
    NativeCheckpoint, evaluate_and_write_cube_with_spin,
};
use quantum_types::Result;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use job_runner::{
    ProgressEvent, execute_deck, parse_backend_request, parse_cube_kind, parse_grid_quality,
    write_executed_artifacts,
};

#[derive(Debug, Deserialize)]
struct RpcRequest {
    #[allow(dead_code)]
    jsonrpc: Option<String>,
    id: Option<Value>,
    method: String,
    #[serde(default)]
    params: Value,
}

#[derive(Debug, Serialize)]
struct RpcResponse {
    jsonrpc: &'static str,
    id: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    result: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    error: Option<RpcErrorObj>,
}

#[derive(Debug, Serialize)]
struct RpcErrorObj {
    code: i32,
    message: String,
}

struct RpcState {
    results: HashMap<String, Value>,
    cancellations: HashMap<String, Arc<AtomicBool>>,
}

pub fn run_rpc_server() -> Result<()> {
    let stdin = io::stdin();
    let mut stdout = io::stdout();
    let mut state = RpcState {
        results: HashMap::new(),
        cancellations: HashMap::new(),
    };

    for line_res in stdin.lock().lines() {
        let line = line_res.map_err(|e| quantum_types::EngineError::Io(e.to_string()))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let req: RpcRequest = match serde_json::from_str(trimmed) {
            Ok(r) => r,
            Err(e) => {
                send_error(&mut stdout, Value::Null, -32700, format!("parse error: {e}"));
                continue;
            }
        };
        let id = req.id.clone().unwrap_or(Value::Null);
        handle_request(&mut state, &mut stdout, id, &req.method, req.params);
    }
    Ok(())
}

fn handle_request(
    state: &mut RpcState,
    out: &mut io::Stdout,
    id: Value,
    method: &str,
    params: Value,
) {
    match method {
        "engine.info" => {
            let all_caps = discover_all_capabilities();
            send_ok(
                out,
                id,
                json!({
                    "engine": "OpenQC-RS",
                    "version": env!("CARGO_PKG_VERSION"),
                    "protocol_version": "1.0",
                    "methods": ["RHF", "UHF", "ROHF", "HF", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "MP2", "CIS", "TD-DFT"],
                    "jobs": ["SP", "Force", "Opt", "Freq"],
                    "features": ["D3BJ", "CPCM", "IEFPCM", "COSMO", "CUDA-PTX-FP64"],
                    "basis_sets": ["STO-3G", "3-21G", "6-31G", "6-31G(d)", "def2-SVP"],
                    "backend": all_caps.first(),
                    "available_backends": all_caps,
                }),
            );
        }
        "job.validate" => {
            let Some(gjf_text) = params.get("gjf_text").and_then(Value::as_str) else {
                send_error(out, id, -32602, "missing params.gjf_text".into());
                return;
            };
            match parse_gjf(gjf_text) {
                Ok(deck) => match load_builtin_basis(&deck.basis_name, &deck.molecule, deck.basis_convention) {
                    Ok(basis) => send_ok(
                        out,
                        id,
                        json!({
                            "valid": true,
                            "errors": [],
                            "estimated_basis_functions": basis.n_basis(),
                            "basis": basis.name,
                        }),
                    ),
                    Err(e) => send_ok(
                        out,
                        id,
                        json!({ "valid": false, "errors": [e.to_string()] }),
                    ),
                },
                Err(e) => send_ok(
                    out,
                    id,
                    json!({ "valid": false, "errors": [e.to_string()] }),
                ),
            }
        }
        "job.submit" => handle_submit(state, out, id, params),
        "job.cancel" => {
            let job_id = params.get("job_id").and_then(Value::as_str).unwrap_or("");
            let cancelled = if let Some(flag) = state.cancellations.get(job_id) {
                flag.store(true, Ordering::Relaxed);
                true
            } else {
                false
            };
            send_ok(out, id, json!({ "cancelled": cancelled }));
        }
        "job.result" => {
            let job_id = params.get("job_id").and_then(Value::as_str).unwrap_or("");
            match state.results.get(job_id) {
                Some(res) => send_ok(out, id, res.clone()),
                None => send_error(out, id, -32004, format!("job '{job_id}' not found")),
            }
        }
        "cube.generate" => handle_cube(out, id, params),
        _ => send_error(out, id, -32601, format!("unknown method '{method}'")),
    }
}

fn handle_submit(state: &mut RpcState, out: &mut io::Stdout, id: Value, params: Value) {
    let job_id = params
        .get("job_id")
        .and_then(Value::as_str)
        .unwrap_or("job-1")
        .to_string();
    let Some(gjf_text) = params.get("gjf_text").and_then(Value::as_str) else {
        send_error(out, id, -32602, "missing params.gjf_text".into());
        return;
    };

    let backend_req = match params.get("backend").and_then(Value::as_str) {
        Some(s) => match parse_backend_request(s) {
            Ok(b) => b,
            Err(e) => {
                send_error(out, id, -32602, e.to_string());
                return;
            }
        },
        None => BackendRequest::Auto,
    };
    let backend = match create_compute_backend(backend_req) {
        Ok(b) => b,
        Err(e) => {
            send_error(out, id, -32002, e.to_string());
            return;
        }
    };

    let deck = match parse_gjf(gjf_text) {
        Ok(d) => d,
        Err(e) => {
            send_error(out, id, -32001, e.to_string());
            return;
        }
    };
    let basis = match load_builtin_basis(&deck.basis_name, &deck.molecule, deck.basis_convention) {
        Ok(b) => b,
        Err(e) => {
            send_error(out, id, -32001, e.to_string());
            return;
        }
    };

    let cancel = Arc::new(AtomicBool::new(false));
    state.cancellations.insert(job_id.clone(), Arc::clone(&cancel));

    send_notification(
        out,
        "event.job_started",
        json!({
            "job_id": job_id,
            "backend": backend.capabilities().backend,
            "nbasis": basis.n_basis(),
            "job_kind": format!("{:?}", deck.job_kind),
        }),
    );

    let mut on_progress = |ev: ProgressEvent<'_>| match ev {
        ProgressEvent::ScfCycle(cyc) => send_notification(
            out,
            "event.scf_cycle",
            json!({
                "job_id": job_id,
                "step": cyc.cycle,
                "energy_ha": cyc.total_energy_ha,
                "delta_e": cyc.delta_energy_ha,
                "rms_dp": cyc.rms_density_change,
                "diis_err": cyc.max_diis_error,
            }),
        ),
        ProgressEvent::OptStep(step) => send_notification(
            out,
            "event.opt_step",
            json!({
                "job_id": job_id,
                "step": step.step,
                "energy_ha": step.energy_ha,
                "max_force": step.max_force,
                "rms_force": step.rms_force,
                "converged": step.converged,
            }),
        ),
        ProgressEvent::Stage(msg) => send_notification(
            out,
            "event.stage",
            json!({ "job_id": job_id, "stage": msg }),
        ),
    };

    let executed = match execute_deck(&deck, backend.as_ref(), Some(&cancel), &mut on_progress) {
        Ok(r) => r,
        Err(e) => {
            send_notification(
                out,
                "event.job_finished",
                json!({ "job_id": job_id, "status": "failed", "error": e.to_string() }),
            );
            send_error(out, id, -32002, e.to_string());
            return;
        }
    };

    let mut fchk_written: Option<String> = None;
    let mut log_written: Option<String> = None;
    let mut ochk_written: Option<String> = None;
    if let Some(work_dir) = params.get("work_dir").and_then(Value::as_str) {
        let dir = PathBuf::from(work_dir);
        let _ = fs::create_dir_all(&dir);
        let lp = dir.join(format!("{job_id}.log"));
        let emit_fchk = params.get("emit_fchk").and_then(Value::as_bool).unwrap_or(true);
        let fp = emit_fchk.then(|| dir.join(format!("{job_id}.fchk")));
        let op = dir.join(format!("{job_id}.ochk"));
        if write_executed_artifacts(&lp, fp.as_deref(), Some(&op), &executed).is_ok() {
            log_written = Some(lp.to_string_lossy().into_owned());
            if let Some(f) = fp
                && executed.fchk_text.is_some()
            {
                fchk_written = Some(f.to_string_lossy().into_owned());
            }
            if executed.checkpoint.is_some() {
                ochk_written = Some(op.to_string_lossy().into_owned());
            }
        }
    }

    send_notification(
        out,
        "event.job_finished",
        json!({
            "job_id": job_id,
            "status": "completed",
            "total_energy_ha": executed.total_energy_ha,
            "fchk_path": fchk_written,
            "log_path": log_written,
            "ochk_path": ochk_written,
        }),
    );

    let summary = json!({
        "accepted": true,
        "job_id": job_id,
        "total_energy_ha": executed.total_energy_ha,
        "cycles": executed.n_cycles,
        "fchk_path": fchk_written,
        "log_path": log_written,
        "ochk_path": ochk_written,
    });
    state.results.insert(job_id, executed.json_payload);
    send_ok(out, id, summary);
}

fn handle_cube(out: &mut io::Stdout, id: Value, params: Value) {
    let Some(chk_path) = params.get("checkpoint_path").and_then(Value::as_str) else {
        send_error(out, id, -32602, "missing params.checkpoint_path".into());
        return;
    };
    let Some(out_path) = params.get("out_path").and_then(Value::as_str) else {
        send_error(out, id, -32602, "missing params.out_path".into());
        return;
    };
    let kind_s = params.get("kind").and_then(Value::as_str).unwrap_or("density");
    let grid_s = params.get("grid").and_then(Value::as_str).unwrap_or("medium");

    let chk = match NativeCheckpoint::load_from_file(&PathBuf::from(chk_path)) {
        Ok(c) => c,
        Err(e) => {
            send_error(out, id, -32001, e.to_string());
            return;
        }
    };
    let kind = match parse_cube_kind(kind_s, chk.rhf.n_occ) {
        Ok(k) => k,
        Err(e) => {
            send_error(out, id, -32602, e.to_string());
            return;
        }
    };
    let quality = match parse_grid_quality(grid_s) {
        Ok(q) => q,
        Err(e) => {
            send_error(out, id, -32602, e.to_string());
            return;
        }
    };
    match evaluate_and_write_cube_with_spin(
        &PathBuf::from(out_path),
        &chk.molecule,
        &chk.basis,
        &chk.rhf,
        chk.spin_density_matrix.as_deref(),
        kind,
        quality,
    ) {
        Ok((dims, integral)) => send_ok(
            out,
            id,
            json!({
                "cube_path": out_path,
                "dimensions": dims,
                "integral": integral,
            }),
        ),
        Err(e) => send_error(out, id, -32002, e.to_string()),
    }
}

fn send_ok(out: &mut io::Stdout, id: Value, result: Value) {
    let resp = RpcResponse {
        jsonrpc: "2.0",
        id,
        result: Some(result),
        error: None,
    };
    let _ = writeln!(out, "{}", serde_json::to_string(&resp).unwrap());
    let _ = out.flush();
}

fn send_error(out: &mut io::Stdout, id: Value, code: i32, message: String) {
    let resp = RpcResponse {
        jsonrpc: "2.0",
        id,
        result: None,
        error: Some(RpcErrorObj { code, message }),
    };
    let _ = writeln!(out, "{}", serde_json::to_string(&resp).unwrap());
    let _ = out.flush();
}

fn send_notification(out: &mut io::Stdout, method: &str, params: Value) {
    let note = json!({
        "jsonrpc": "2.0",
        "method": method,
        "params": params,
    });
    let _ = writeln!(out, "{}", serde_json::to_string(&note).unwrap());
    let _ = out.flush();
}
