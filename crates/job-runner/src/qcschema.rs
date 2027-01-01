//! QCSchema v1 (`AtomicInput` / `AtomicResult`) interoperability and OpenQC Results Schema 2.
//!
//! - Schema 1 (`--results-schema 1` or `OPENQC_RESULTS_SCHEMA=1`): legacy OpenQC envelope.
//! - Schema 2 (default from `0.3.0`): OpenQC envelope (`schema_version: 2`) plus an embedded
//!   `qcschema_output` object conforming to QCSchema `AtomicResult` (v1).

use compute_backend::ComputeBackend;
use input_parser::{ParsedJobDeck, parse_gjf};
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use serde_json::{Value, json};

use crate::{ExecutedJob, execute_deck};

/// Resolve the active results schema version (`1` or `2`).
///
/// Precedence: explicit CLI override -> `OPENQC_RESULTS_SCHEMA` env var -> default `2`.
pub fn resolve_results_schema(cli_override: Option<u32>) -> Result<u32> {
    let raw = match cli_override {
        Some(v) => v,
        None => match std::env::var("OPENQC_RESULTS_SCHEMA") {
            Ok(s) if !s.trim().is_empty() => s.trim().parse::<u32>().map_err(|_| {
                EngineError::InvalidGeometry(format!(
                    "invalid OPENQC_RESULTS_SCHEMA='{s}' (expected 1 or 2)"
                ))
            })?,
            _ => 2,
        },
    };
    if raw == 1 || raw == 2 {
        Ok(raw)
    } else {
        Err(EngineError::UnsupportedFeature(format!(
            "unsupported results schema version {raw} (expected 1 or 2)"
        )))
    }
}

/// Convert a [`Molecule`] into a QCSchema v1 molecule dictionary (geometry in Bohr).
#[must_use]
pub fn molecule_to_qcschema(mol: &Molecule) -> Value {
    let symbols: Vec<&str> = mol.atoms.iter().map(|a| a.element.symbol).collect();
    let mut geometry: Vec<f64> = Vec::with_capacity(mol.atoms.len() * 3);
    for a in &mol.atoms {
        geometry.push(a.position_bohr.0[0]);
        geometry.push(a.position_bohr.0[1]);
        geometry.push(a.position_bohr.0[2]);
    }
    json!({
        "symbols": symbols,
        "geometry": geometry,
        "molecular_charge": f64::from(mol.charge.0),
        "molecular_multiplicity": i64::from(mol.multiplicity.0),
    })
}

/// Build a QCSchema v1 `AtomicResult` (`qcschema_output`) from an [`ExecutedJob`].
#[must_use]
pub fn build_qcschema_atomic_result(
    job: &ExecutedJob,
    driver: &str,
    method: &str,
    basis: &str,
    keywords: &Value,
) -> Value {
    let return_result = match driver {
        "gradient" => {
            if let Some(ref g) = job.gradient_au {
                let mut flat = Vec::with_capacity(g.len() * 3);
                for row in g {
                    flat.extend_from_slice(row);
                }
                json!(flat)
            } else {
                json!(job.total_energy_ha)
            }
        }
        "hessian" => {
            if let Some(h) = job
                .json_payload
                .get("vibrations")
                .and_then(|v| v.get("hessian_ha_per_bohr2"))
                .and_then(Value::as_array)
            {
                let mut flat = Vec::new();
                for row in h {
                    if let Some(cols) = row.as_array() {
                        for v in cols {
                            if let Some(f) = v.as_f64() {
                                flat.push(f);
                            }
                        }
                    } else if let Some(f) = row.as_f64() {
                        flat.push(f);
                    }
                }
                json!(flat)
            } else {
                json!(job.total_energy_ha)
            }
        }
        _ => json!(job.total_energy_ha),
    };

    let mut properties = serde_json::Map::new();
    properties.insert("return_energy".into(), json!(job.total_energy_ha));
    properties.insert(
        "calcinfo_natom".into(),
        json!(job.final_molecule.atoms.len()),
    );
    if let Some(nb) = job.json_payload.get("n_basis").and_then(Value::as_u64) {
        properties.insert("calcinfo_nbasis".into(), json!(nb));
    }
    if let Some(na) = job.json_payload.get("n_alpha").and_then(Value::as_u64) {
        properties.insert("calcinfo_nalpha".into(), json!(na));
    }
    if let Some(nb) = job.json_payload.get("n_beta").and_then(Value::as_u64) {
        properties.insert("calcinfo_nbeta".into(), json!(nb));
    } else if let Some(nocc) = job.json_payload.get("n_occ").and_then(Value::as_u64) {
        properties.insert("calcinfo_nalpha".into(), json!(nocc));
        properties.insert("calcinfo_nbeta".into(), json!(nocc));
    }
    if let Some(en) = job
        .json_payload
        .get("nuclear_repulsion_ha")
        .and_then(Value::as_f64)
    {
        properties.insert("nuclear_repulsion_energy".into(), json!(en));
    }
    properties.insert("scf_iterations".into(), json!(job.n_cycles));
    properties.insert("scf_total_energy".into(), json!(job.total_energy_ha));
    if let Some(dip) = job
        .json_payload
        .get("dipole_au")
        .and_then(Value::as_array)
        .filter(|a| a.len() == 3)
    {
        properties.insert("scf_dipole_moment".into(), Value::Array(dip.clone()));
    }

    let mut doc = json!({
        "schema_name": "qcschema_output",
        "schema_version": 1,
        "molecule": molecule_to_qcschema(&job.final_molecule),
        "driver": driver,
        "model": {
            "method": method,
            "basis": basis,
        },
        "keywords": if keywords.is_object() { keywords.clone() } else { json!({}) },
        "provenance": {
            "creator": "OpenQC",
            "version": env!("CARGO_PKG_VERSION"),
            "routine": "openqc.run",
        },
        "return_result": return_result,
        "properties": Value::Object(properties),
        "success": true,
    });
    if let Some(eps) = job
        .json_payload
        .get("alpha_orbital_energies_ha")
        .or_else(|| job.json_payload.get("orbital_energies_ha"))
    {
        doc["wavefunction"] = json!({
            "basis": {
                "name": basis,
            },
            "scf_eigenvalues_a": eps,
        });
    }
    doc
}

/// Build an OpenQC results JSON document in either schema `1` (legacy) or schema `2` (default).
#[must_use]
pub fn build_results_document(job: &ExecutedJob, schema_version: u32) -> Value {
    if schema_version == 1 {
        return json!({
            "schema_version": 1,
            "job": {
                "summary": job.summary_line,
                "n_cycles": job.n_cycles,
                "engine_version": env!("CARGO_PKG_VERSION"),
            },
            "energy": {
                "total_energy_ha": job.total_energy_ha,
            },
            "payload": job.json_payload,
        });
    }
    let driver = if job.json_payload.get("vibrations").is_some() {
        "hessian"
    } else if job.gradient_au.is_some() {
        "gradient"
    } else {
        "energy"
    };
    let method = job
        .json_payload
        .get("functional")
        .and_then(Value::as_str)
        .or_else(|| job.json_payload.get("method").and_then(Value::as_str))
        .unwrap_or("unknown");
    let basis = job
        .json_payload
        .get("basis")
        .and_then(Value::as_str)
        .unwrap_or("unknown");
    let qc_out = build_qcschema_atomic_result(job, driver, method, basis, &json!({}));
    let mut doc = json!({
        "schema_version": 2,
        "job": {
            "summary": job.summary_line,
            "n_cycles": job.n_cycles,
            "engine_version": env!("CARGO_PKG_VERSION"),
        },
        "energy": {
            "total_energy_ha": job.total_energy_ha,
        },
        "qcschema_output": qc_out,
        "payload": job.json_payload,
    });
    if let Some(sym) = job.json_payload.get("symmetry") {
        doc["symmetry"] = sym.clone();
    }
    doc
}

/// Build a QCSchema v1 error `AtomicResult` for unsupported drivers/keywords or failures.
#[must_use]
pub fn build_qcschema_error_result(input: &Value, error_type: &str, error_message: &str) -> Value {
    json!({
        "schema_name": "qcschema_output",
        "schema_version": 1,
        "input_data": input,
        "molecule": input.get("molecule").cloned().unwrap_or_else(|| json!({})),
        "driver": input.get("driver").cloned().unwrap_or_else(|| json!("energy")),
        "model": input.get("model").cloned().unwrap_or_else(|| json!({"method": "unknown", "basis": "unknown"})),
        "keywords": input.get("keywords").cloned().unwrap_or_else(|| json!({})),
        "provenance": {
            "creator": "OpenQC",
            "version": env!("CARGO_PKG_VERSION"),
            "routine": "openqc.run.qcschema",
        },
        "return_result": Value::Null,
        "properties": {},
        "success": false,
        "error": {
            "error_type": error_type,
            "error_message": error_message,
        }
    })
}

/// Parse a QCSchema v1 `AtomicInput` JSON value into a [`ParsedJobDeck`].
pub fn qcschema_input_to_deck(input: &Value) -> Result<(ParsedJobDeck, String, String, String)> {
    let schema_name = input
        .get("schema_name")
        .and_then(Value::as_str)
        .unwrap_or("qcschema_input");
    if schema_name != "qcschema_input" {
        return Err(EngineError::UnsupportedFeature(format!(
            "unsupported QCSchema schema_name '{schema_name}' (expected 'qcschema_input')"
        )));
    }
    let driver = input
        .get("driver")
        .and_then(Value::as_str)
        .ok_or_else(|| EngineError::InvalidGeometry("missing QCSchema 'driver'".into()))?;
    let job_kw = match driver {
        "energy" | "properties" => "SP",
        "gradient" => "Force",
        "hessian" => "Freq",
        other => {
            return Err(EngineError::UnsupportedFeature(format!(
                "unsupported QCSchema driver '{other}' (expected energy|gradient|hessian|properties)"
            )));
        }
    };
    let model = input
        .get("model")
        .ok_or_else(|| EngineError::InvalidGeometry("missing QCSchema 'model'".into()))?;
    let method = model
        .get("method")
        .and_then(Value::as_str)
        .ok_or_else(|| EngineError::InvalidGeometry("missing QCSchema 'model.method'".into()))?;
    let basis = model
        .get("basis")
        .and_then(Value::as_str)
        .ok_or_else(|| EngineError::InvalidGeometry("missing QCSchema 'model.basis'".into()))?;

    let mol = input
        .get("molecule")
        .ok_or_else(|| EngineError::InvalidGeometry("missing QCSchema 'molecule'".into()))?;
    let symbols = mol
        .get("symbols")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            EngineError::InvalidGeometry("missing QCSchema 'molecule.symbols'".into())
        })?;
    let geom = mol
        .get("geometry")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            EngineError::InvalidGeometry("missing QCSchema 'molecule.geometry'".into())
        })?;
    if geom.len() != symbols.len() * 3 {
        return Err(EngineError::InvalidGeometry(
            "QCSchema molecule.geometry length must equal 3 * len(symbols)".into(),
        ));
    }
    let charge = mol
        .get("molecular_charge")
        .and_then(Value::as_f64)
        .unwrap_or(0.0)
        .round() as i32;
    let mult = mol
        .get("molecular_multiplicity")
        .and_then(Value::as_u64)
        .unwrap_or(1) as u16;

    // Validate optional keywords (reject unknown keys instead of silently ignoring).
    let mut extra_route = String::new();
    if let Some(kws) = input.get("keywords").and_then(Value::as_object) {
        for (k, v) in kws {
            match k.to_ascii_lowercase().as_str() {
                "scf_type" | "reference" => {
                    if let Some(s) = v.as_str()
                        && (s.eq_ignore_ascii_case("df") || s.eq_ignore_ascii_case("ri"))
                    {
                        extra_route.push_str(" RI-J");
                    }
                }
                "maxiter" | "max_cycles" => {}
                "e_convergence" | "energy_tol" => {}
                other => {
                    return Err(EngineError::UnsupportedFeature(format!(
                        "unsupported QCSchema keyword '{other}'"
                    )));
                }
            }
        }
    }

    let bohr_to_ang = quantum_types::BOHR_TO_ANGSTROM;
    let mut gjf =
        format!("#P {method}/{basis} {job_kw}{extra_route}\n\nqcschema_input\n\n{charge} {mult}\n");
    for (idx, sym_v) in symbols.iter().enumerate() {
        let sym = sym_v
            .as_str()
            .ok_or_else(|| EngineError::InvalidGeometry("non-string element symbol".into()))?;
        let x = geom[idx * 3].as_f64().ok_or_else(|| {
            EngineError::InvalidGeometry("non-numeric geometry coordinate".into())
        })? * bohr_to_ang;
        let y = geom[idx * 3 + 1].as_f64().ok_or_else(|| {
            EngineError::InvalidGeometry("non-numeric geometry coordinate".into())
        })? * bohr_to_ang;
        let z = geom[idx * 3 + 2].as_f64().ok_or_else(|| {
            EngineError::InvalidGeometry("non-numeric geometry coordinate".into())
        })? * bohr_to_ang;
        gjf.push_str(&format!("{sym:2} {x:18.12} {y:18.12} {z:18.12}\n"));
    }
    let deck = parse_gjf(&gjf)?;
    Ok((
        deck,
        driver.to_string(),
        method.to_string(),
        basis.to_string(),
    ))
}

/// Execute a QCSchema v1 `AtomicInput` JSON value and always return a valid `AtomicResult` JSON
/// (encoding unsupported features or errors with `success: false` and `error`).
pub fn execute_qcschema_input(input: &Value, backend: &dyn ComputeBackend) -> Value {
    let (deck, driver, method, basis) = match qcschema_input_to_deck(input) {
        Ok(x) => x,
        Err(e) => {
            return build_qcschema_error_result(input, "unsupported_input", &e.to_string());
        }
    };
    let keywords = input.get("keywords").cloned().unwrap_or_else(|| json!({}));
    match execute_deck(&deck, backend, None, &mut |_| {}) {
        Ok(job) => build_qcschema_atomic_result(&job, &driver, &method, &basis, &keywords),
        Err(e) => build_qcschema_error_result(input, "runtime_error", &e.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use compute_backend::CpuReferenceBackend;

    #[test]
    fn qcschema_roundtrip_energy_gradient_and_error() {
        let _guard = crate::TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let input = json!({
            "schema_name": "qcschema_input",
            "schema_version": 1,
            "driver": "energy",
            "model": { "method": "HF", "basis": "STO-3G" },
            "molecule": {
                "symbols": ["H", "H"],
                "geometry": [0.0, 0.0, 0.0, 0.0, 0.0, 1.4],
                "molecular_charge": 0.0,
                "molecular_multiplicity": 1
            }
        });
        let backend = CpuReferenceBackend::detect();
        let res = execute_qcschema_input(&input, &backend);
        assert_eq!(res["schema_name"], "qcschema_output");
        assert_eq!(res["schema_version"], 1);
        assert_eq!(res["success"], true);
        let e = res["return_result"].as_f64().expect("energy f64");
        assert!(
            (e - (-1.116_759)).abs() < 1.0e-3,
            "unexpected H2 HF/STO-3G E={e}"
        );
        assert_eq!(res["properties"]["calcinfo_natom"], 2);
        assert_eq!(res["properties"]["calcinfo_nbasis"], 2);

        // Gradient driver
        let mut grad_in = input.clone();
        grad_in["driver"] = json!("gradient");
        let grad_res = execute_qcschema_input(&grad_in, &backend);
        assert_eq!(grad_res["success"], true);
        assert_eq!(grad_res["return_result"].as_array().map(Vec::len), Some(6));

        // Unsupported driver returns valid QCSchema error result
        let mut bad_in = input.clone();
        bad_in["driver"] = json!("hessian_magic");
        let bad_res = execute_qcschema_input(&bad_in, &backend);
        assert_eq!(bad_res["success"], false);
        assert!(bad_res["error"]["error_message"].as_str().is_some());
    }

    #[test]
    fn results_schema_1_and_2_layouts() {
        let _guard = crate::TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let input = json!({
            "schema_name": "qcschema_input",
            "schema_version": 1,
            "driver": "energy",
            "model": { "method": "HF", "basis": "STO-3G" },
            "molecule": {
                "symbols": ["H", "H"],
                "geometry": [0.0, 0.0, 0.0, 0.0, 0.0, 1.4],
                "molecular_charge": 0.0,
                "molecular_multiplicity": 1
            }
        });
        let (deck, _, _, _) = qcschema_input_to_deck(&input).unwrap();
        let backend = CpuReferenceBackend::detect();
        let job = execute_deck(&deck, &backend, None, &mut |_| {}).unwrap();

        let s1 = build_results_document(&job, 1);
        assert_eq!(s1["schema_version"], 1);
        assert!(s1.get("qcschema_output").is_none());
        assert!(s1["payload"].is_object());

        let s2 = build_results_document(&job, 2);
        assert_eq!(s2["schema_version"], 2);
        assert_eq!(s2["qcschema_output"]["schema_name"], "qcschema_output");
        assert_eq!(s2["qcschema_output"]["success"], true);
        assert_eq!(
            s2["energy"]["total_energy_ha"],
            s2["qcschema_output"]["return_result"]
        );
    }
}
