//! OpenQC Validation Matrix runner, report writer, and sync-gate tests.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use compute_backend::CpuReferenceBackend;
use input_parser::parse_gjf;
use job_runner::{execute_deck, wb97xd_dispersion_energy_ha};
use serde::Deserialize;

const BOHR_TO_ANGSTROM: f64 = 0.529_177_210_903;
const DEBYE_TO_AU: f64 = 1.0 / 2.541_746_473;

/// Supported electronic structure methods advertised by `engine-cli` / `input-parser`.
pub const SUPPORTED_METHODS: &[&str] = &[
    "RHF", "UHF", "ROHF", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "TPSS", "M06-2X", "wB97X-D",
    "MP2", "UMP2", "CCSD", "CCSD(T)", "CASSCF", "CIS", "TD-DFT",
];

#[derive(Debug, Clone)]
pub struct MatrixRow {
    pub id: String,
    pub feature: String,
    pub method: String,
    pub basis: String,
    pub convention: String,
    pub molecule: String,
    pub property: String,
    pub speed: String,
    pub registry_key: String,
    pub scf_tol: f64,
    pub eri_tol: f64,
    pub grid_kind: String,
    pub grid_response: String,
    pub reference_program: String,
    pub reference_version: String,
    pub reference_value: Option<f64>,
    pub tolerance: f64,
    pub status: String,
    pub notes: String,
}

#[derive(Debug, Clone)]
pub struct MoleculeDef {
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<(String, f64, f64, f64)>,
}

#[derive(Debug, Deserialize)]
struct ReferenceJson {
    #[serde(default)]
    pub reference_value: serde_json::Value,
    #[serde(default)]
    pub pyscf_version: String,
    #[serde(default)]
    pub pyscf_nao: Option<u64>,
    #[serde(default)]
    pub eigenvalues_ppm: Option<Vec<[f64; 3]>>,
    #[serde(default)]
    pub optimized_molecule: Option<OptimizedMolJson>,
    #[serde(default)]
    pub freq_wavenumber_cm1: Option<Vec<f64>>,
    #[serde(default)]
    pub n_imag: Option<usize>,
}

#[derive(Debug, Deserialize)]
struct OptimizedMolJson {
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<(String, f64, f64, f64)>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RowOutcome {
    Pass,
    Fail,
    Error,
    KnownMismatch,
    PendingReference,
}

#[derive(Debug, Clone)]
pub struct RowResult {
    pub row: MatrixRow,
    pub outcome: RowOutcome,
    pub reference_summary: String,
    pub actual_summary: String,
    pub abs_diff: Option<f64>,
    pub ref_version: String,
}

#[must_use]
pub fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(Path::parent)
        .expect("workspace root")
        .to_path_buf()
}

pub fn load_matrix(path: &Path) -> Result<Vec<MatrixRow>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    let mut rows = Vec::new();
    let mut cur: BTreeMap<String, String> = BTreeMap::new();

    let flush =
        |map: &mut BTreeMap<String, String>, out: &mut Vec<MatrixRow>| -> Result<(), String> {
            if map.is_empty() {
                return Ok(());
            }
            let get = |k: &str| -> Result<String, String> {
                map.get(k)
                    .cloned()
                    .ok_or_else(|| format!("missing field '{k}' in matrix.toml"))
            };
            let row = MatrixRow {
                id: get("id")?,
                feature: get("feature")?,
                method: get("method")?,
                basis: get("basis")?,
                convention: get("convention")?,
                molecule: get("molecule")?,
                property: get("property")?,
                speed: get("speed")?,
                registry_key: get("registry_key")?,
                scf_tol: get("scf_tol")?.parse::<f64>().map_err(|e| e.to_string())?,
                eri_tol: get("eri_tol")?.parse::<f64>().map_err(|e| e.to_string())?,
                grid_kind: get("grid_kind")?,
                grid_response: get("grid_response")?,
                reference_program: get("reference_program")?,
                reference_version: get("reference_version")?,
                reference_value: map
                    .get("reference_value")
                    .and_then(|v| v.parse::<f64>().ok()),
                tolerance: get("tolerance")?
                    .parse::<f64>()
                    .map_err(|e| e.to_string())?,
                status: get("status")?,
                notes: get("notes")?,
            };
            out.push(row);
            map.clear();
            Ok(())
        };

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line == "[[row]]" {
            flush(&mut cur, &mut rows)?;
            continue;
        }
        if let Some((k, v)) = line.split_once('=') {
            let key = k.trim().to_string();
            let val = v.trim().trim_matches('"').to_string();
            cur.insert(key, val);
        }
    }
    flush(&mut cur, &mut rows)?;
    Ok(rows)
}

pub fn load_molecules(path: &Path) -> Result<BTreeMap<String, MoleculeDef>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    let mut out = BTreeMap::new();
    let mut cur_name: Option<String> = None;
    let mut charge = 0i32;
    let mut mult = 1u32;
    let mut atoms: Vec<(String, f64, f64, f64)> = Vec::new();
    let mut in_atoms = false;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some(name) = line
            .strip_prefix("[molecules.")
            .and_then(|s| s.strip_suffix(']'))
        {
            if let Some(prev) = cur_name.take() {
                out.insert(
                    prev,
                    MoleculeDef {
                        charge,
                        multiplicity: mult,
                        atoms: std::mem::take(&mut atoms),
                    },
                );
            }
            cur_name = Some(name.to_string());
            charge = 0;
            mult = 1;
            in_atoms = false;
            continue;
        }
        if line.starts_with("atoms") {
            in_atoms = true;
            continue;
        }
        if in_atoms {
            if line == "]" {
                in_atoms = false;
                continue;
            }
            let cleaned = line.trim_matches(|c| c == '[' || c == ']' || c == ',');
            let parts: Vec<&str> = cleaned
                .split(',')
                .map(|s| s.trim().trim_matches('"'))
                .collect();
            if parts.len() == 4 {
                let sym = parts[0].to_string();
                let x = parts[1].parse::<f64>().map_err(|e| e.to_string())?;
                let y = parts[2].parse::<f64>().map_err(|e| e.to_string())?;
                let z = parts[3].parse::<f64>().map_err(|e| e.to_string())?;
                atoms.push((sym, x, y, z));
            }
            continue;
        }
        if let Some((k, v)) = line.split_once('=') {
            match k.trim() {
                "charge" => charge = v.trim().parse::<i32>().map_err(|e| e.to_string())?,
                "multiplicity" => mult = v.trim().parse::<u32>().map_err(|e| e.to_string())?,
                _ => {}
            }
        }
    }
    if let Some(prev) = cur_name.take() {
        out.insert(
            prev,
            MoleculeDef {
                charge,
                multiplicity: mult,
                atoms,
            },
        );
    }
    Ok(out)
}

fn build_gjf(row: &MatrixRow, mol: &MoleculeDef) -> String {
    let conv = if row.convention == "spherical" {
        "5D 7F"
    } else {
        "6D 10F"
    };
    let job_kw = match row.property.as_str() {
        "gradient_max_ha_bohr" | "dispersion_grad_max_ha_bohr" => " Force",
        "freq_cm1" | "zpe_ha" => " Freq",
        "opt_energy_ha" => {
            if row.feature == "Opt=Tight" {
                " Opt=Tight"
            } else {
                " Opt"
            }
        }
        "ts_imag_freq_cm1" => " Opt=TS",
        "nmr_iso_ppm" => " NMR",
        _ => "",
    };
    let grid_kw = match row.grid_kind.as_str() {
        "none" => "",
        "coarse_same_grid" => " Int=Grid=Coarse",
        _ => " Int=Grid=UltraFine",
    };
    let disp_kw = match row.feature.as_str() {
        "D3BJ" => " EmpiricalDispersion=GD3BJ",
        "D3ZERO" => " EmpiricalDispersion=GD3",
        "D3BJ_ATM" => " EmpiricalDispersion=GD3BJ-ATM",
        "D4" => " EmpiricalDispersion=D4",
        "D4_2B" => " EmpiricalDispersion=D4(2B)",
        "D4S" => " EmpiricalDispersion=D4S",
        _ => "",
    };
    let scrf_kw = if row.reference_program == "PySCF-PCM" {
        let solvent = if row.id.ends_with("_chloroform") {
            "Chloroform"
        } else {
            "Water"
        };
        let model = match row.feature.as_str() {
            "IEFPCM" => "IEFPCM",
            "COSMO" => "COSMO",
            _ => "CPCM",
        };
        format!(" SCRF=({model},Solvent={solvent})")
    } else {
        String::new()
    };
    let df_kw = match row.feature.as_str() {
        "RI-J" => " RI-J",
        "RI-JK" => " RI-JK",
        "RI-MP2" => " RI-MP2",
        _ => "",
    };
    let (method_tok, td_kw) = match row.method.as_str() {
        "CIS" => ("RHF", " CIS=(NStates=5)"),
        "B3LYP TDA" => ("B3LYP", " TDA=(NStates=5)"),
        "B3LYP TD" => ("B3LYP", " TD=(NStates=5)"),
        "PBE0 TDA" => ("PBE0", " TDA=(NStates=5)"),
        "PBE0 TD" => ("PBE0", " TD=(NStates=5)"),
        other => (other, ""),
    };
    let mut gjf = format!(
        "#P {method_tok}/{}{job_kw}{td_kw}{grid_kw}{disp_kw}{scrf_kw}{df_kw} {conv}\n\n{}\n\n{} {}\n",
        row.basis, row.id, mol.charge, mol.multiplicity
    );
    for (sym, x, y, z) in &mol.atoms {
        let _ = writeln!(gjf, "{sym} {x:.12} {y:.12} {z:.12}");
    }
    gjf.push('\n');
    gjf
}

pub fn compare_property(
    property: &str,
    ref_val: &serde_json::Value,
    total_energy_ha: f64,
    json_payload: &serde_json::Value,
) -> Result<(f64, String, String), String> {
    match property {
        "dispersion_grad_max_ha_bohr" => {
            let r_rows = ref_val.as_array().ok_or_else(|| {
                "missing or non-numeric reference dispersion_grad_max_ha_bohr".to_string()
            })?;
            if r_rows.is_empty() {
                return Err("empty reference dispersion_grad_max_ha_bohr array".to_string());
            }
            let a_rows = json_payload
                .get("dispersion_gradient_ha_per_bohr")
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| {
                    "missing OpenQC dispersion_gradient_ha_per_bohr array".to_string()
                })?;
            if a_rows.len() != r_rows.len() {
                return Err(format!(
                    "dispersion gradient atom count mismatch: OpenQC {} vs reference {}",
                    a_rows.len(),
                    r_rows.len()
                ));
            }
            let mut max_d = 0.0_f64;
            let mut max_r = 0.0_f64;
            let mut max_a = 0.0_f64;
            for (atom_idx, (rv, av)) in r_rows.iter().zip(a_rows.iter()).enumerate() {
                let r_xyz = rv
                    .as_array()
                    .ok_or_else(|| format!("non-array reference grad row at atom {atom_idx}"))?;
                let a_xyz = av
                    .as_array()
                    .ok_or_else(|| format!("non-array OpenQC grad row at atom {atom_idx}"))?;
                if r_xyz.len() != 3 || a_xyz.len() != 3 {
                    return Err(format!(
                        "dispersion gradient row length mismatch at atom {atom_idx}: {} vs {}",
                        a_xyz.len(),
                        r_xyz.len()
                    ));
                }
                for c in 0..3 {
                    let r_v = r_xyz[c].as_f64().ok_or_else(|| {
                        format!("non-numeric reference grad component ({atom_idx}, {c})")
                    })?;
                    let a_v = a_xyz[c].as_f64().ok_or_else(|| {
                        format!("non-numeric OpenQC grad component ({atom_idx}, {c})")
                    })?;
                    if !r_v.is_finite() || !a_v.is_finite() {
                        return Err(format!(
                            "non-finite dispersion grad component ({atom_idx}, {c})"
                        ));
                    }
                    max_r = max_r.max(r_v.abs());
                    max_a = max_a.max(a_v.abs());
                    max_d = max_d.max((a_v - r_v).abs());
                }
            }
            Ok((max_d, format!("{max_r:.10}"), format!("{max_a:.10}")))
        }
        "dispersion_ha" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "missing or non-numeric reference dispersion_ha".to_string())?;
            if !r.is_finite() {
                return Err("non-finite reference dispersion_ha".to_string());
            }
            let a = json_payload
                .get("dispersion_energy_ha")
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| "missing or non-numeric OpenQC dispersion_energy_ha".to_string())?;
            if !a.is_finite() {
                return Err("non-finite OpenQC dispersion_energy_ha".to_string());
            }
            Ok(((a - r).abs(), format!("{r:.10}"), format!("{a:.10}")))
        }
        "energy_ha" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "missing or non-numeric reference energy_ha".to_string())?;
            if !r.is_finite() {
                return Err("non-finite reference energy_ha".to_string());
            }
            if !total_energy_ha.is_finite() {
                return Err("non-finite OpenQC total_energy_ha".to_string());
            }
            Ok((
                (total_energy_ha - r).abs(),
                format!("{r:.10}"),
                format!("{total_energy_ha:.10}"),
            ))
        }
        "dipole_au" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "missing or non-numeric reference dipole_au".to_string())?;
            if !r.is_finite() {
                return Err("non-finite reference dipole_au".to_string());
            }
            let dip_debye = json_payload
                .get("dipole_debye")
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| "missing or non-numeric OpenQC dipole_debye".to_string())?;
            if !dip_debye.is_finite() {
                return Err("non-finite OpenQC dipole_debye".to_string());
            }
            let a = dip_debye * DEBYE_TO_AU;
            Ok(((a - r).abs(), format!("{r:.6}"), format!("{a:.6}")))
        }
        "gradient_max_ha_bohr" => {
            let r = ref_val.as_f64().ok_or_else(|| {
                "missing or non-numeric reference gradient_max_ha_bohr".to_string()
            })?;
            if !r.is_finite() {
                return Err("non-finite reference gradient_max_ha_bohr".to_string());
            }
            let arr = json_payload
                .get("gradient")
                .and_then(|g| g.get("gradient_ha_per_bohr"))
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC gradient.gradient_ha_per_bohr".to_string())?;
            if arr.is_empty() {
                return Err("empty OpenQC gradient array".to_string());
            }
            let mut max_g = 0.0_f64;
            for (atom_idx, row_v) in arr.iter().enumerate() {
                let xyz = row_v
                    .as_array()
                    .ok_or_else(|| format!("non-array gradient row at atom {atom_idx}"))?;
                if xyz.len() != 3 {
                    return Err(format!(
                        "gradient row length {} != 3 at atom {atom_idx}",
                        xyz.len()
                    ));
                }
                for (c_idx, c) in xyz.iter().enumerate() {
                    let v = c.as_f64().ok_or_else(|| {
                        format!("non-numeric gradient component ({atom_idx}, {c_idx})")
                    })?;
                    if !v.is_finite() {
                        return Err(format!(
                            "non-finite gradient component ({atom_idx}, {c_idx})"
                        ));
                    }
                    max_g = max_g.max(v.abs());
                }
            }
            Ok(((max_g - r).abs(), format!("{r:.7}"), format!("{max_g:.7}")))
        }
        "freq_cm1" => {
            let r_arr = ref_val
                .as_array()
                .ok_or_else(|| "missing or non-array reference freq_cm1".to_string())?;
            if r_arr.is_empty() {
                return Err("empty reference freq_cm1 array".to_string());
            }
            let mut r_vec = Vec::with_capacity(r_arr.len());
            for (i, v) in r_arr.iter().enumerate() {
                let f = v
                    .as_f64()
                    .ok_or_else(|| format!("non-numeric reference freq_cm1[{i}]"))?;
                if !f.is_finite() {
                    return Err(format!("non-finite reference freq_cm1[{i}]"));
                }
                r_vec.push(f);
            }
            let a_arr = json_payload
                .get("modes")
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC modes array".to_string())?;
            if a_arr.is_empty() {
                return Err("empty OpenQC modes array".to_string());
            }
            let mut a_vec = Vec::with_capacity(a_arr.len());
            for (i, m) in a_arr.iter().enumerate() {
                let f = m
                    .get("frequency_cm1")
                    .and_then(serde_json::Value::as_f64)
                    .ok_or_else(|| {
                        format!("missing/non-numeric OpenQC modes[{i}].frequency_cm1")
                    })?;
                if !f.is_finite() {
                    return Err(format!("non-finite OpenQC modes[{i}].frequency_cm1"));
                }
                a_vec.push(f);
            }
            if a_vec.len() != r_vec.len() {
                return Err(format!(
                    "frequency count mismatch: OpenQC {} vs reference {}",
                    a_vec.len(),
                    r_vec.len()
                ));
            }
            let max_d = r_vec
                .iter()
                .zip(a_vec.iter())
                .map(|(r, a)| (r - a).abs())
                .fold(0.0_f64, f64::max);
            Ok((max_d, format!("{r_vec:.2?}"), format!("{a_vec:.2?}")))
        }
        "opt_energy_ha" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "non-numeric reference opt_energy_ha".to_string())?;
            if !r.is_finite() || !total_energy_ha.is_finite() {
                return Err("non-finite opt_energy_ha".to_string());
            }
            Ok((
                (total_energy_ha - r).abs(),
                format!("{r:.10}"),
                format!("{total_energy_ha:.10}"),
            ))
        }
        "zpe_ha" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "non-numeric reference zpe_ha".to_string())?;
            let a = json_payload
                .get("thermochemistry")
                .and_then(|t| t.get("zero_point_energy_ha"))
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| "missing OpenQC thermochemistry.zero_point_energy_ha".to_string())?;
            if !r.is_finite() || !a.is_finite() {
                return Err("non-finite zpe_ha".to_string());
            }
            Ok(((a - r).abs(), format!("{r:.8}"), format!("{a:.8}")))
        }
        "excitation_energies_ha" => {
            let r_arr = ref_val
                .as_array()
                .ok_or_else(|| "missing reference excitation_energies_ha array".to_string())?;
            if r_arr.is_empty() {
                return Err("empty reference excitation_energies_ha array".to_string());
            }
            let states = json_payload
                .get("tddft")
                .or_else(|| json_payload.get("cis"))
                .and_then(|x| x.get("states"))
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC cis/tddft.states array".to_string())?;
            if states.len() < r_arr.len() {
                return Err(format!(
                    "excited-state count mismatch: OpenQC {} < reference {}",
                    states.len(),
                    r_arr.len()
                ));
            }
            let mut max_d = 0.0_f64;
            let mut r_vec = Vec::with_capacity(r_arr.len());
            let mut a_vec = Vec::with_capacity(r_arr.len());
            for (i, rv) in r_arr.iter().enumerate() {
                let r = rv
                    .as_f64()
                    .ok_or_else(|| format!("non-numeric reference excitation[{i}]"))?;
                let a = states[i]
                    .get("excitation_energy_ha")
                    .and_then(serde_json::Value::as_f64)
                    .ok_or_else(|| format!("missing OpenQC states[{i}].excitation_energy_ha"))?;
                if !r.is_finite() || !a.is_finite() {
                    return Err(format!("non-finite excitation[{i}]"));
                }
                r_vec.push(r);
                a_vec.push(a);
                max_d = max_d.max((a - r).abs());
            }
            Ok((max_d, format!("{r_vec:.6?}"), format!("{a_vec:.6?}")))
        }
        "wb97xd_dispersion_ha" => {
            let r = ref_val
                .as_f64()
                .ok_or_else(|| "non-numeric reference wb97xd_dispersion_ha".to_string())?;
            let a = json_payload
                .get("wb97xd_dispersion_energy_ha")
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| {
                    "missing OpenQC wb97xd_dispersion_energy_ha (run with OPENQC_WB97XD_DISP=1)"
                        .to_string()
                })?;
            if !r.is_finite() || !a.is_finite() {
                return Err("non-finite wb97xd_dispersion_ha".to_string());
            }
            Ok(((a - r).abs(), format!("{r:.12}"), format!("{a:.12}")))
        }
        "ts_imag_freq_cm1" => {
            let r = ref_val.as_f64().ok_or_else(|| {
                "non-numeric reference ts_imag_freq_cm1 (expected negative cm^-1 value)".to_string()
            })?;
            if !r.is_finite() || r >= 0.0 {
                return Err(format!(
                    "reference hcn_hnc_ts_hf_sto3g.json has no imaginary mode (ts_imag_freq_cm1={r}); regenerate at OpenQC TS geometry"
                ));
            }
            let a_modes = json_payload
                .get("vibrations")
                .and_then(|v| v.get("modes"))
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC vibrations.modes".to_string())?;
            let imag_modes: Vec<f64> = a_modes
                .iter()
                .filter_map(|m| m.get("frequency_cm1").and_then(serde_json::Value::as_f64))
                .filter(|&f| f < 0.0)
                .collect();
            if imag_modes.len() != 1 {
                return Err(format!(
                    "expected exactly 1 imaginary mode in OpenQC TS result, found {}",
                    imag_modes.len()
                ));
            }
            let a = imag_modes[0];
            Ok((
                (a - r).abs(),
                format!("{r:.2} cm^-1"),
                format!("{a:.2} cm^-1"),
            ))
        }
        "nmr_iso_ppm" => {
            let r_arr = ref_val
                .as_array()
                .ok_or_else(|| "missing or non-array reference nmr_iso_ppm".to_string())?;
            if r_arr.is_empty() {
                return Err("empty reference nmr_iso_ppm array".to_string());
            }
            let mut r_vec = Vec::with_capacity(r_arr.len());
            for (i, v) in r_arr.iter().enumerate() {
                let f = v
                    .as_f64()
                    .ok_or_else(|| format!("non-numeric reference nmr_iso_ppm[{i}]"))?;
                if !f.is_finite() {
                    return Err(format!("non-finite reference nmr_iso_ppm[{i}]"));
                }
                r_vec.push(f);
            }
            let a_arr = json_payload
                .get("nmr")
                .and_then(|n| n.get("atom_shieldings"))
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC nmr.atom_shieldings array".to_string())?;
            if a_arr.is_empty() {
                return Err("empty OpenQC nmr.atom_shieldings array".to_string());
            }
            let mut a_vec = Vec::with_capacity(a_arr.len());
            for (i, a) in a_arr.iter().enumerate() {
                let f = a
                    .get("isotropic_ppm")
                    .and_then(serde_json::Value::as_f64)
                    .ok_or_else(|| {
                        format!("missing/non-numeric OpenQC nmr.atom_shieldings[{i}].isotropic_ppm")
                    })?;
                if !f.is_finite() {
                    return Err(format!(
                        "non-finite OpenQC nmr.atom_shieldings[{i}].isotropic_ppm"
                    ));
                }
                a_vec.push(f);
            }
            if a_vec.len() != r_vec.len() {
                return Err(format!(
                    "NMR atom count mismatch: OpenQC {} vs reference {}",
                    a_vec.len(),
                    r_vec.len()
                ));
            }
            let max_d = r_vec
                .iter()
                .zip(a_vec.iter())
                .map(|(r, a)| (r - a).abs())
                .fold(0.0_f64, f64::max);
            Ok((max_d, format!("{r_vec:.2?}"), format!("{a_vec:.2?}")))
        }
        "ecp_diag" => {
            let r_nelec = ref_val
                .get("n_electrons")
                .and_then(serde_json::Value::as_i64)
                .ok_or_else(|| "missing reference ecp_diag.n_electrons".to_string())?;
            let a_nelec = json_payload
                .get("n_electrons")
                .and_then(serde_json::Value::as_i64)
                .ok_or_else(|| "missing OpenQC ecp_diag.n_electrons".to_string())?;
            if r_nelec != a_nelec {
                return Err(format!(
                    "n_electrons mismatch: OpenQC {a_nelec} vs reference {r_nelec}"
                ));
            }
            let cmp_vec = |key: &str| -> Result<f64, String> {
                let r_arr = ref_val
                    .get(key)
                    .and_then(serde_json::Value::as_array)
                    .ok_or_else(|| format!("missing reference ecp_diag.{key}"))?;
                let a_arr = json_payload
                    .get(key)
                    .and_then(serde_json::Value::as_array)
                    .ok_or_else(|| format!("missing OpenQC ecp_diag.{key}"))?;
                if r_arr.is_empty() || a_arr.len() != r_arr.len() {
                    return Err(format!(
                        "{key} length mismatch: OpenQC {} vs reference {}",
                        a_arr.len(),
                        r_arr.len()
                    ));
                }
                let mut md = 0.0_f64;
                for (i, (rv, av)) in r_arr.iter().zip(a_arr.iter()).enumerate() {
                    let rf = rv
                        .as_f64()
                        .ok_or_else(|| format!("non-numeric reference {key}[{i}]"))?;
                    let af = av
                        .as_f64()
                        .ok_or_else(|| format!("non-numeric OpenQC {key}[{i}]"))?;
                    if !rf.is_finite() || !af.is_finite() {
                        return Err(format!("non-finite {key}[{i}]"));
                    }
                    md = md.max((af - rf).abs());
                }
                Ok(md)
            };
            let d_core = cmp_vec("core_charge_removed_per_atom")?;
            let d_s = cmp_vec("s_eigenvalues")?;
            let d_h0 = cmp_vec("h_no_ecp_eigenvalues")?;
            let d_h1 = cmp_vec("h_with_ecp_eigenvalues")?;
            let mut max_d = d_core.max(d_s).max(d_h0).max(d_h1);
            if let Some(ref_per_l) = ref_val
                .get("v_ecp_per_l_eigenvalues")
                .and_then(serde_json::Value::as_object)
            {
                let act_per_l = json_payload
                    .get("v_ecp_per_l_eigenvalues")
                    .and_then(serde_json::Value::as_object)
                    .ok_or_else(|| "missing OpenQC ecp_diag.v_ecp_per_l_eigenvalues".to_string())?;
                for (lbl, r_arr_v) in ref_per_l {
                    let r_arr = r_arr_v
                        .as_array()
                        .ok_or_else(|| format!("invalid reference v_ecp_per_l.{lbl}"))?;
                    let a_arr = act_per_l
                        .get(lbl)
                        .and_then(serde_json::Value::as_array)
                        .ok_or_else(|| format!("missing OpenQC v_ecp_per_l.{lbl}"))?;
                    if a_arr.len() != r_arr.len() {
                        return Err(format!(
                            "v_ecp_per_l.{lbl} length mismatch: OpenQC {} vs reference {}",
                            a_arr.len(),
                            r_arr.len()
                        ));
                    }
                    for (i, (rv, av)) in r_arr.iter().zip(a_arr.iter()).enumerate() {
                        let rf = rv
                            .as_f64()
                            .ok_or_else(|| format!("non-numeric ref v_ecp_per_l.{lbl}[{i}]"))?;
                        let af = av
                            .as_f64()
                            .ok_or_else(|| format!("non-numeric OpenQC v_ecp_per_l.{lbl}[{i}]"))?;
                        if !rf.is_finite() || !af.is_finite() {
                            return Err(format!("non-finite v_ecp_per_l.{lbl}[{i}]"));
                        }
                        max_d = max_d.max((af - rf).abs());
                    }
                }
            }
            Ok((
                max_d,
                format!("nelec={r_nelec}"),
                format!("nelec={a_nelec}, dS={d_s:.2e}, dH0={d_h0:.2e}, dH1={d_h1:.2e}"),
            ))
        }
        "ecp_params" => {
            let r_atoms = ref_val
                .get("ecp_parameters")
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing reference ecp_params.ecp_parameters".to_string())?;
            let a_atoms = json_payload
                .get("ecp_parameters")
                .and_then(serde_json::Value::as_array)
                .ok_or_else(|| "missing OpenQC ecp_params.ecp_parameters".to_string())?;
            if r_atoms.is_empty() || r_atoms.len() != a_atoms.len() {
                return Err(format!(
                    "ecp_parameters atom count mismatch: OpenQC {} vs reference {}",
                    a_atoms.len(),
                    r_atoms.len()
                ));
            }
            let mut max_d = 0.0_f64;
            let mut n_terms_total = 0usize;
            for (ia, (ra, aa)) in r_atoms.iter().zip(a_atoms.iter()).enumerate() {
                let r_core = ra
                    .get("n_core_electrons")
                    .and_then(serde_json::Value::as_i64);
                let a_core = aa
                    .get("n_core_electrons")
                    .and_then(serde_json::Value::as_i64);
                if r_core != a_core {
                    return Err(format!(
                        "atom[{ia}] n_core_electrons mismatch: OpenQC {a_core:?} vs ref {r_core:?}"
                    ));
                }
                let r_chans = ra
                    .get("channels")
                    .and_then(serde_json::Value::as_array)
                    .ok_or_else(|| format!("missing ref channels[{ia}]"))?;
                let a_chans = aa
                    .get("channels")
                    .and_then(serde_json::Value::as_array)
                    .ok_or_else(|| format!("missing OpenQC channels[{ia}]"))?;
                if r_chans.len() != a_chans.len() {
                    return Err(format!(
                        "atom[{ia}] channel count mismatch: OpenQC {} vs ref {}",
                        a_chans.len(),
                        r_chans.len()
                    ));
                }
                for (ic, (rc, ac)) in r_chans.iter().zip(a_chans.iter()).enumerate() {
                    let r_am = rc
                        .get("angular_momentum")
                        .and_then(serde_json::Value::as_i64);
                    let a_am = ac
                        .get("angular_momentum")
                        .and_then(serde_json::Value::as_i64);
                    if r_am != a_am {
                        return Err(format!(
                            "atom[{ia}] channel[{ic}] AM mismatch: OpenQC {a_am:?} vs ref {r_am:?}"
                        ));
                    }
                    let r_terms = rc
                        .get("terms")
                        .and_then(serde_json::Value::as_array)
                        .ok_or_else(|| format!("missing ref terms[{ia}][{ic}]"))?;
                    let a_terms = ac
                        .get("terms")
                        .and_then(serde_json::Value::as_array)
                        .ok_or_else(|| format!("missing OpenQC terms[{ia}][{ic}]"))?;
                    if r_terms.len() != a_terms.len() {
                        return Err(format!(
                            "atom[{ia}] channel[{ic}] term count mismatch: OpenQC {} vs ref {}",
                            a_terms.len(),
                            r_terms.len()
                        ));
                    }
                    for (it, (rt, at)) in r_terms.iter().zip(a_terms.iter()).enumerate() {
                        let rp_r = rt.get("r_power").and_then(serde_json::Value::as_i64);
                        let rp_a = at.get("r_power").and_then(serde_json::Value::as_i64);
                        if rp_r != rp_a {
                            return Err(format!(
                                "atom[{ia}] ch[{ic}] term[{it}] r_power mismatch: {rp_a:?} vs {rp_r:?}"
                            ));
                        }
                        for fld in ["exponent", "coefficient"] {
                            let rf = rt
                                .get(fld)
                                .and_then(serde_json::Value::as_f64)
                                .ok_or_else(|| format!("missing ref {fld}"))?;
                            let af = at
                                .get(fld)
                                .and_then(serde_json::Value::as_f64)
                                .ok_or_else(|| format!("missing OpenQC {fld}"))?;
                            if !rf.is_finite() || !af.is_finite() {
                                return Err(format!("non-finite {fld}"));
                            }
                            max_d = max_d.max((af - rf).abs());
                        }
                        n_terms_total += 1;
                    }
                }
            }
            Ok((
                max_d,
                format!("{n_terms_total} terms"),
                format!("max_d={max_d:.2e}"),
            ))
        }
        other => Err(format!("unsupported matrix property: {other}")),
    }
}

pub fn evaluate_row(
    root: &Path,
    row: &MatrixRow,
    molecules: &BTreeMap<String, MoleculeDef>,
) -> RowResult {
    let ref_path = root
        .join("validation/reference")
        .join(format!("{}.json", row.id));
    let ref_json: Option<ReferenceJson> = fs::read_to_string(&ref_path)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok());

    let Some(ref_data) = ref_json else {
        return RowResult {
            row: row.clone(),
            outcome: RowOutcome::PendingReference,
            reference_summary: "pending".into(),
            actual_summary: "not run".into(),
            abs_diff: None,
            ref_version: row.reference_version.clone(),
        };
    };

    let mol_def = if row.molecule == "h2o_opt_pyscf" {
        match &ref_data.optimized_molecule {
            Some(opt) => MoleculeDef {
                charge: opt.charge,
                multiplicity: opt.multiplicity,
                atoms: opt.atoms.clone(),
            },
            None => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::PendingReference,
                    reference_summary: "missing optimized_molecule".into(),
                    actual_summary: "not run".into(),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        }
    } else {
        molecules[&row.molecule].clone()
    };

    let gjf = build_gjf(row, &mol_def);
    let mut deck = parse_gjf(&gjf).expect("matrix row GJF must parse");
    deck.scf_config.energy_tol = row.scf_tol;
    deck.scf_config.eri_threshold = row.eri_tol;
    let (total_energy_ha, json_payload) = if row.property == "ecp_diag"
        || row.property == "ecp_params"
    {
        let ch_filter: Option<&[i32]> = match row.grid_kind.as_str() {
            "ecp_local" => Some(&[-1]),
            "ecp_local_s" => Some(&[-1, 0]),
            "ecp_local_sp" => Some(&[-1, 0, 1]),
            _ => None,
        };
        match job_runner::export_ecp_diag_json_with_channels(&deck, ch_filter).and_then(|s| {
            serde_json::from_str(&s).map_err(|e| quantum_types::EngineError::Io(e.to_string()))
        }) {
            Ok(v) => (0.0, v),
            Err(e) => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::Error,
                    reference_summary: "-".into(),
                    actual_summary: format!("ERROR: {e}"),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        }
    } else if row.property == "wb97xd_dispersion_ha" {
        match wb97xd_dispersion_energy_ha(&deck.molecule) {
            Ok(e_disp) => (
                e_disp,
                serde_json::json!({ "wb97xd_dispersion_energy_ha": e_disp }),
            ),
            Err(e) => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::Error,
                    reference_summary: "-".into(),
                    actual_summary: format!("ERROR: {e}"),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        }
    } else if row.property == "dispersion_grad_max_ha_bohr" {
        let backend = CpuReferenceBackend::detect();
        let d3_res = match execute_deck(&deck, &backend, None, &mut |_| {}) {
            Ok(r) => r,
            Err(quantum_types::EngineError::UnsupportedFeature(msg))
                if (deck.empirical_dispersion_d3bj
                    && msg.contains("s-dftd3 shared library not found"))
                    || msg.contains("dftd4 shared library not found")
                    || msg.contains("libxc shared library not found") =>
            {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::PendingReference,
                    reference_summary: "-".into(),
                    actual_summary: format!(
                        "SKIPPED: optional runtime library not installed ({msg})"
                    ),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
            Err(e) => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::Error,
                    reference_summary: "-".into(),
                    actual_summary: format!("ERROR: {e}"),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        };
        let mut plain_deck = deck.clone();
        plain_deck.empirical_dispersion_d3bj = false;
        plain_deck.dispersion_scheme = None;
        let plain_res = match execute_deck(&plain_deck, &backend, None, &mut |_| {}) {
            Ok(r) => r,
            Err(e) => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::Error,
                    reference_summary: "-".into(),
                    actual_summary: format!("ERROR (plain): {e}"),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        };
        let g_d3 = d3_res
            .json_payload
            .get("gradient")
            .and_then(|g| g.get("gradient_ha_per_bohr"))
            .and_then(serde_json::Value::as_array);
        let g_plain = plain_res
            .json_payload
            .get("gradient")
            .and_then(|g| g.get("gradient_ha_per_bohr"))
            .and_then(serde_json::Value::as_array);
        let mut payload = d3_res.json_payload.clone();
        if let (Some(ad), Some(ap)) = (g_d3, g_plain)
            && ad.len() == ap.len()
        {
            let mut diff_rows = Vec::with_capacity(ad.len());
            for (rd, rp) in ad.iter().zip(ap.iter()) {
                if let (Some(xd), Some(xp)) = (rd.as_array(), rp.as_array())
                    && xd.len() == 3
                    && xp.len() == 3
                {
                    let mut xyz = Vec::with_capacity(3);
                    for c in 0..3 {
                        if let (Some(vd), Some(vp)) = (xd[c].as_f64(), xp[c].as_f64()) {
                            xyz.push(serde_json::json!(vd - vp));
                        }
                    }
                    if xyz.len() == 3 {
                        diff_rows.push(serde_json::Value::Array(xyz));
                    }
                }
            }
            if diff_rows.len() == ad.len() {
                payload["dispersion_gradient_ha_per_bohr"] = serde_json::Value::Array(diff_rows);
            }
        }
        (d3_res.total_energy_ha, payload)
    } else {
        let backend = CpuReferenceBackend::detect();
        match execute_deck(&deck, &backend, None, &mut |_| {}) {
            Ok(r) => (r.total_energy_ha, r.json_payload),
            Err(quantum_types::EngineError::UnsupportedFeature(msg))
                if (deck.empirical_dispersion_d3bj
                    && msg.contains("s-dftd3 shared library not found"))
                    || msg.contains("dftd4 shared library not found")
                    || msg.contains("libxc shared library not found") =>
            {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::PendingReference,
                    reference_summary: "-".into(),
                    actual_summary: format!(
                        "SKIPPED: optional runtime library not installed ({msg})"
                    ),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
            Err(e) => {
                return RowResult {
                    row: row.clone(),
                    outcome: RowOutcome::Error,
                    reference_summary: "-".into(),
                    actual_summary: format!("ERROR: {e}"),
                    abs_diff: None,
                    ref_version: ref_data.pyscf_version,
                };
            }
        }
    };

    if let Some(ref_nao) = ref_data.pyscf_nao
        && let Some(act_nao) = json_payload
            .get("n_basis")
            .and_then(serde_json::Value::as_u64)
        && act_nao != ref_nao
    {
        return RowResult {
            row: row.clone(),
            outcome: RowOutcome::Error,
            reference_summary: format!("nao={ref_nao}"),
            actual_summary: format!(
                "ERROR: basis function count mismatch (OpenQC {act_nao} vs PySCF {ref_nao})"
            ),
            abs_diff: None,
            ref_version: ref_data.pyscf_version,
        };
    }

    if row.property == "ts_imag_freq_cm1"
        && let Some(ref freqs) = ref_data.freq_wavenumber_cm1
    {
        let n_imag_actual = freqs.iter().filter(|&&f| f < 0.0).count();
        if let Some(n_imag_decl) = ref_data.n_imag
            && n_imag_decl != n_imag_actual
        {
            return RowResult {
                row: row.clone(),
                outcome: RowOutcome::Error,
                reference_summary: format!("n_imag={n_imag_decl}"),
                actual_summary: format!(
                    "ERROR: reference n_imag mismatch ({n_imag_decl} vs {n_imag_actual} negative modes)"
                ),
                abs_diff: None,
                ref_version: ref_data.pyscf_version,
            };
        }
    }

    match compare_property(
        &row.property,
        &ref_data.reference_value,
        total_energy_ha,
        &json_payload,
    ) {
        Ok((abs_diff, ref_sum, act_sum)) => {
            let mut eig_ok = true;
            let mut act_summary = act_sum;
            if row.property == "nmr_iso_ppm"
                && let Some(ref ref_eigs) = ref_data.eigenvalues_ppm
            {
                let a_arr = json_payload
                    .get("nmr")
                    .and_then(|n| n.get("atom_shieldings"))
                    .and_then(serde_json::Value::as_array);
                let Some(a_arr) = a_arr else {
                    return RowResult {
                        row: row.clone(),
                        outcome: RowOutcome::Error,
                        reference_summary: ref_sum,
                        actual_summary:
                            "ERROR: missing OpenQC nmr.atom_shieldings for eigenvalue check".into(),
                        abs_diff: Some(abs_diff),
                        ref_version: ref_data.pyscf_version,
                    };
                };
                if a_arr.len() != ref_eigs.len() {
                    return RowResult {
                        row: row.clone(),
                        outcome: RowOutcome::Error,
                        reference_summary: ref_sum,
                        actual_summary: format!(
                            "ERROR: eigenvalue atom count mismatch ({} vs {})",
                            a_arr.len(),
                            ref_eigs.len()
                        ),
                        abs_diff: Some(abs_diff),
                        ref_version: ref_data.pyscf_version,
                    };
                }
                let mut max_ed = 0.0_f64;
                for (i, (a, re)) in a_arr.iter().zip(ref_eigs.iter()).enumerate() {
                    let Some(ae) = a
                        .get("eigenvalues_ppm")
                        .and_then(serde_json::Value::as_array)
                    else {
                        return RowResult {
                            row: row.clone(),
                            outcome: RowOutcome::Error,
                            reference_summary: ref_sum,
                            actual_summary: format!(
                                "ERROR: missing OpenQC nmr.atom_shieldings[{i}].eigenvalues_ppm"
                            ),
                            abs_diff: Some(abs_diff),
                            ref_version: ref_data.pyscf_version,
                        };
                    };
                    if ae.len() != 3 {
                        return RowResult {
                            row: row.clone(),
                            outcome: RowOutcome::Error,
                            reference_summary: ref_sum,
                            actual_summary: format!(
                                "ERROR: eigenvalue length mismatch at atom {i} ({} != 3)",
                                ae.len()
                            ),
                            abs_diff: Some(abs_diff),
                            ref_version: ref_data.pyscf_version,
                        };
                    }
                    let mut a_sorted = [0.0_f64; 3];
                    for c in 0..3 {
                        let Some(v) = ae[c].as_f64() else {
                            return RowResult {
                                row: row.clone(),
                                outcome: RowOutcome::Error,
                                reference_summary: ref_sum,
                                actual_summary: format!("ERROR: non-numeric eigenvalue ({i}, {c})"),
                                abs_diff: Some(abs_diff),
                                ref_version: ref_data.pyscf_version,
                            };
                        };
                        if !v.is_finite() || !re[c].is_finite() {
                            return RowResult {
                                row: row.clone(),
                                outcome: RowOutcome::Error,
                                reference_summary: ref_sum,
                                actual_summary: format!("ERROR: non-finite eigenvalue ({i}, {c})"),
                                abs_diff: Some(abs_diff),
                                ref_version: ref_data.pyscf_version,
                            };
                        }
                        a_sorted[c] = v;
                    }
                    let mut r_sorted = *re;
                    a_sorted.sort_by(f64::total_cmp);
                    r_sorted.sort_by(f64::total_cmp);
                    for c in 0..3 {
                        max_ed = max_ed.max((a_sorted[c] - r_sorted[c]).abs());
                    }
                }
                if max_ed > 0.1 {
                    eig_ok = false;
                }
                act_summary = format!("{act_summary} (max_deig={max_ed:.3e})");
            }
            let within = abs_diff <= row.tolerance && eig_ok;
            let outcome = if row.status == "known_mismatch" {
                RowOutcome::KnownMismatch
            } else if within {
                RowOutcome::Pass
            } else {
                RowOutcome::Fail
            };
            let _ = BOHR_TO_ANGSTROM;
            RowResult {
                row: row.clone(),
                outcome,
                reference_summary: ref_sum,
                actual_summary: act_summary,
                abs_diff: Some(abs_diff),
                ref_version: ref_data.pyscf_version,
            }
        }
        Err(err) => RowResult {
            row: row.clone(),
            outcome: RowOutcome::Error,
            reference_summary: "-".into(),
            actual_summary: format!("ERROR: {err}"),
            abs_diff: None,
            ref_version: ref_data.pyscf_version,
        },
    }
}

pub fn run_matrix(include_slow: bool) -> Result<Vec<RowResult>, String> {
    run_matrix_filtered(include_slow, None)
}

pub fn run_matrix_filtered(
    include_slow: bool,
    only_ids: Option<&std::collections::HashSet<String>>,
) -> Result<Vec<RowResult>, String> {
    let root = workspace_root();
    let rows = load_matrix(&root.join("validation/matrix.toml"))?;
    let molecules = load_molecules(&root.join("validation/molecules.toml"))?;
    let progress = std::env::var_os("OPENQC_VALIDATION_PROGRESS").is_some_and(|v| v != "0");
    let mut results = Vec::new();
    let selected: Vec<MatrixRow> = rows
        .into_iter()
        .filter(|r| {
            let speed_ok = include_slow || r.speed != "slow" || only_ids.is_some();
            let id_ok = only_ids.is_none_or(|s| s.contains(&r.id));
            speed_ok && id_ok
        })
        .collect();
    let total = selected.len();
    for (idx, row) in selected.into_iter().enumerate() {
        let t0 = std::time::Instant::now();
        let res = evaluate_row(&root, &row, &molecules);
        if progress {
            eprintln!(
                "[{}/{}] {:?} {} ({:.2}s)",
                idx + 1,
                total,
                res.outcome,
                res.row.id,
                t0.elapsed().as_secs_f64()
            );
        }
        results.push(res);
    }
    Ok(results)
}

pub fn write_report_md(root: &Path, results: &[RowResult]) -> Result<(), String> {
    let mut out = String::new();
    let _ = writeln!(out, "# OpenQC Validation Report\n");
    let _ = writeln!(
        out,
        "| ID | Feature | Molecule | Basis (`conv`) | Property | Reference | OpenQC | `\\|diff\\|` | Tol | Status |"
    );
    let _ = writeln!(out, "|---|---|---|---|---|---|---|---|---|---|");
    for r in results {
        let status = match r.outcome {
            RowOutcome::Pass => "PASS",
            RowOutcome::Fail => "FAIL",
            RowOutcome::Error => "ERROR",
            RowOutcome::KnownMismatch => "KNOWN_MISMATCH",
            RowOutcome::PendingReference => "PENDING_REF",
        };
        let diff_s = r
            .abs_diff
            .map_or_else(|| "-".into(), |d| format!("{d:.3e}"));
        let _ = writeln!(
            out,
            "| `{}` | {} | {} | {} (`{}`) | `{}` | `{}` | `{}` | `{}` | `{:.1e}` | **{}** |",
            r.row.id,
            r.row.feature,
            r.row.molecule,
            r.row.basis,
            r.row.convention,
            r.row.property,
            r.reference_summary,
            r.actual_summary,
            diff_s,
            r.row.tolerance,
            status
        );
    }
    fs::write(root.join("validation/report.md"), out)
        .map_err(|e| format!("write validation/report.md: {e}"))
}

pub fn render_readme_table(results: &[RowResult]) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "| Feature / Method | Tested Molecule, Basis & Quantity | `\\|diff\\|` | Tol | Status | Test / Source |"
    );
    let _ = writeln!(out, "|---|---|---|---|---|---|");
    for r in results {
        let diff_s = r
            .abs_diff
            .map_or_else(|| "-".into(), |d| format!("{d:.3e}"));
        let status_s = match r.outcome {
            RowOutcome::Pass => r.row.status.clone(),
            RowOutcome::Fail => "FAIL".to_string(),
            RowOutcome::Error => "ERROR".to_string(),
            RowOutcome::KnownMismatch => "known_mismatch".to_string(),
            RowOutcome::PendingReference => "pending_ref".to_string(),
        };
        let _ = writeln!(
            out,
            "| `{}` | `{}` / `{}` (`{}`) `{}` | `{}` | `{:.1e}` | `{}` | `validation/matrix.toml` (`{}`) |",
            r.row.feature,
            r.row.molecule,
            r.row.basis,
            r.row.convention,
            r.row.property,
            diff_s,
            r.row.tolerance,
            status_s,
            r.row.id
        );
    }
    out
}

fn utc_today_ymd() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs() as i64;
    let z = secs.div_euclid(86_400) + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = mp + if mp < 10 { 3 } else { -9 };
    let y = y + if m <= 2 { 1 } else { 0 };
    format!("{y:04}-{m:02}-{d:02}")
}

/// Promote any `known_mismatch` row whose current result passes within tolerance to `validated`
/// in `validation/matrix.toml`, updating only `status` and `notes`.
pub fn promote_known_mismatch_rows(
    root: &Path,
    results: &[RowResult],
    note: &str,
) -> Result<usize, String> {
    let mut promotable: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for r in results {
        let eligible = (r.row.status == "known_mismatch" && r.outcome == RowOutcome::KnownMismatch)
            || (r.row.status == "pending_ref" && r.outcome == RowOutcome::Pass);
        if eligible
            && let Some(d) = r.abs_diff
            && d <= r.row.tolerance
        {
            promotable.insert(r.row.id.as_str(), (d, r.row.tolerance));
        }
    }
    if promotable.is_empty() {
        return Ok(0);
    }

    let matrix_path = root.join("validation/matrix.toml");
    let raw = fs::read_to_string(&matrix_path).map_err(|e| format!("read matrix.toml: {e}"))?;
    let date_str = utc_today_ymd();
    let escaped_note = note.replace('\\', "\\\\").replace('"', "\\\"");
    let line_ending = if raw.contains("\r\n") { "\r\n" } else { "\n" };

    let mut out_lines: Vec<String> = Vec::new();
    let mut current_id: Option<String> = None;
    let mut promoted_ids = std::collections::HashSet::new();

    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed == "[[row]]" {
            current_id = None;
            out_lines.push(line.to_string());
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("id = ") {
            let id_val = rest.trim().trim_matches('"').to_string();
            current_id = Some(id_val);
            out_lines.push(line.to_string());
            continue;
        }
        if let Some(ref id) = current_id
            && let Some(&(diff, tol)) = promotable.get(id.as_str())
        {
            if trimmed.starts_with("status = ") {
                out_lines.push("status = \"validated\"".to_string());
                promoted_ids.insert(id.clone());
                continue;
            }
            if trimmed.starts_with("notes = ") {
                out_lines.push(format!(
                    "notes = \"{escaped_note}; measured diff={diff:.3e} <= tol={tol:.1e} ({date_str})\""
                ));
                continue;
            }
        }
        out_lines.push(line.to_string());
    }

    let mut new_raw = out_lines.join(line_ending);
    if raw.ends_with('\n') {
        new_raw.push_str(line_ending);
    }
    fs::write(&matrix_path, new_raw).map_err(|e| format!("write matrix.toml: {e}"))?;
    Ok(promoted_ids.len())
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use input_parser::EXPERIMENTAL_METHODS;

    use super::*;

    #[cfg(not(debug_assertions))]
    #[test]
    fn fast_validation_matrix_rows_match_committed_references() {
        let results = run_matrix(false).expect("run fast matrix");
        assert!(!results.is_empty());
        let mut failures = Vec::new();
        for r in &results {
            if r.outcome == RowOutcome::Fail || r.outcome == RowOutcome::Error {
                failures.push(format!(
                    "{}: outcome={:?} diff={:?} actual={} tol={:.2e}",
                    r.row.id, r.outcome, r.abs_diff, r.actual_summary, r.row.tolerance
                ));
            } else if r.outcome == RowOutcome::KnownMismatch
                && r.abs_diff.is_some_and(|d| d <= r.row.tolerance)
            {
                failures.push(format!(
                    "{}: stale known_mismatch (diff={:?} <= tol={:.2e}); run --promote",
                    r.row.id, r.abs_diff, r.row.tolerance
                ));
            }
        }
        assert!(
            failures.is_empty(),
            "Validation matrix failures:\n{}",
            failures.join("\n")
        );
    }

    #[test]
    fn experimental_registry_in_sync_with_validation_matrix() {
        let root = workspace_root();
        let rows = load_matrix(&root.join("validation/matrix.toml")).expect("matrix");
        let validated_keys: HashSet<&str> = rows
            .iter()
            .filter(|r| r.status == "validated")
            .map(|r| r.registry_key.as_str())
            .collect();

        // 1. A method may leave EXPERIMENTAL_METHODS only if a matching row is validated.
        //    Exceptions:
        //    - ECP/GenECP remains in EXPERIMENTAL_METHODS because only LANL2DZ s/p energies & 1e
        //      integrals are validated while d/f valence, spherical d, and ECP gradients remain
        //      experimental.
        for exp in EXPERIMENTAL_METHODS {
            if *exp == "ECP/GenECP" {
                continue;
            }
            assert!(
                !validated_keys.contains(exp),
                "Method '{exp}' is in EXPERIMENTAL_METHODS AND marked validated in matrix.toml"
            );
        }

        // 2. Every supported method is either in EXPERIMENTAL_METHODS or covered in matrix.toml.
        let all_keys: HashSet<&str> = rows.iter().map(|r| r.registry_key.as_str()).collect();
        let exp_set: HashSet<&str> = EXPERIMENTAL_METHODS.iter().copied().collect();
        for method in SUPPORTED_METHODS {
            let in_exp = exp_set.contains(method)
                || ((*method == "CIS" || *method == "TD-DFT")
                    && exp_set.contains("Excited states (CIS/TD-DFT)"));
            let in_matrix = all_keys.contains(method);
            assert!(
                in_exp || in_matrix,
                "Supported method '{method}' is neither in EXPERIMENTAL_METHODS nor in validation/matrix.toml"
            );
        }

        // 3. A method with any failing (known_mismatch/failed) row and no passing (validated) row
        //    must be in EXPERIMENTAL_METHODS.
        let failed_keys: HashSet<&str> = rows
            .iter()
            .filter(|r| r.status == "known_mismatch" || r.status == "failed")
            .map(|r| r.registry_key.as_str())
            .collect();
        for key in failed_keys {
            if !validated_keys.contains(key) {
                assert!(
                    exp_set.contains(key),
                    "Method '{key}' has failing rows and no passing validated row, so it must be in EXPERIMENTAL_METHODS"
                );
            }
        }
    }

    #[test]
    fn readme_contains_validation_table_markers() {
        let root = workspace_root();
        let readme = fs::read_to_string(root.join("README.md")).expect("README.md");
        assert!(readme.contains("<!-- VALIDATION_TABLE_START -->"));
        assert!(readme.contains("<!-- VALIDATION_TABLE_END -->"));
    }

    #[test]
    fn compare_property_rejects_missing_empty_nan_and_length_mismatch() {
        use serde_json::json;

        // energy_ha: NaN / inf / missing ref
        assert!(compare_property("energy_ha", &json!(-76.0), f64::NAN, &json!({})).is_err());
        assert!(compare_property("energy_ha", &json!(-76.0), f64::INFINITY, &json!({})).is_err());
        assert!(compare_property("energy_ha", &json!(null), -76.0, &json!({})).is_err());

        // dipole_au: missing or non-numeric dipole_debye must error, never fold to 0.0
        assert!(compare_property("dipole_au", &json!(0.8), 0.0, &json!({})).is_err());
        assert!(
            compare_property(
                "dipole_au",
                &json!(0.8),
                0.0,
                &json!({"dipole_debye": null})
            )
            .is_err()
        );

        // gradient_max_ha_bohr: missing, empty, or wrong row shape must error
        assert!(compare_property("gradient_max_ha_bohr", &json!(0.01), 0.0, &json!({})).is_err());
        assert!(
            compare_property(
                "gradient_max_ha_bohr",
                &json!(0.01),
                0.0,
                &json!({"gradient": {"gradient_ha_per_bohr": []}})
            )
            .is_err()
        );
        assert!(
            compare_property(
                "gradient_max_ha_bohr",
                &json!(0.01),
                0.0,
                &json!({"gradient": {"gradient_ha_per_bohr": [[0.0, 0.0]]}})
            )
            .is_err()
        );

        // freq_cm1: missing, empty, or length mismatch must error; valid "modes" succeeds
        let r_freqs = json!([1600.0, 3600.0, 3700.0]);
        assert!(compare_property("freq_cm1", &r_freqs, 0.0, &json!({})).is_err());
        assert!(compare_property("freq_cm1", &r_freqs, 0.0, &json!({"modes": []})).is_err());
        assert!(
            compare_property(
                "freq_cm1",
                &r_freqs,
                0.0,
                &json!({"modes": [{"frequency_cm1": 1600.0}]})
            )
            .is_err()
        );
        let ok = compare_property(
            "freq_cm1",
            &r_freqs,
            0.0,
            &json!({"modes": [
                {"frequency_cm1": 1600.5},
                {"frequency_cm1": 3600.0},
                {"frequency_cm1": 3700.0}
            ]}),
        )
        .expect("valid modes");
        assert!((ok.0 - 0.5).abs() < 1e-12);
    }

    #[test]
    fn iodine_lanl2dz_analytic_eigenvalues_vs_openqc_and_pyscf() {
        use basis_sets::{BasisConvention, cartesian_normalization, load_builtin_basis};
        use linear_algebra::Matrix64;
        use molecule_model::{Atom, Molecule};
        use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};
        use std::f64::consts::PI;

        let radial_int = |k: i32, p: f64| -> f64 {
            match k {
                0 => PI.sqrt() / (2.0 * p.sqrt()),
                1 => 1.0 / (2.0 * p),
                2 => PI.sqrt() / (4.0 * p.powf(1.5)),
                3 => 1.0 / (2.0 * p * p),
                4 => 3.0 * PI.sqrt() / (8.0 * p.powf(2.5)),
                _ => panic!("unsupported k = {k}"),
            }
        };

        let root = workspace_root();
        let molecules = load_molecules(&root.join("validation/molecules.toml")).unwrap();
        let rows = load_matrix(&root.join("validation/matrix.toml")).unwrap();
        let row = rows
            .iter()
            .find(|r| r.id == "ecp_diag_i_lanl2dz")
            .expect("ecp_diag_i_lanl2dz row");
        let mol_def = &molecules[&row.molecule];
        let gjf = build_gjf(row, mol_def);
        let deck = parse_gjf(&gjf).expect("GJF");

        let i_el = Element::from_symbol("I").unwrap();
        let mol = Molecule::new(
            "I",
            vec![Atom::from_bohr(i_el, Bohr3::new(0.0, 0.0, 0.0))],
            Charge(0),
            SpinMultiplicity(2),
        )
        .unwrap();
        let basis = load_builtin_basis("LANL2DZ", &mol, Some(BasisConvention::Cartesian)).unwrap();
        let n = basis.n_basis();

        let analytic_v = |allowed: Option<&[i32]>| -> Matrix64 {
            let mut mat = Matrix64::zeros(n, n);
            let ecp = &basis.ecps[0];
            for (ia, sa) in basis.shells.iter().enumerate() {
                let la = sa.angular_momentum.0;
                let off_a = basis.shell_ao_offsets[ia];
                let nfa = sa.n_functions();
                for (ib, sb) in basis.shells.iter().enumerate() {
                    let lb = sb.angular_momentum.0;
                    let off_b = basis.shell_ao_offsets[ib];
                    if la != lb {
                        continue;
                    }
                    let mut val = 0.0;
                    for chan in &ecp.channels {
                        let am = i32::from(chan.angular_momentum);
                        if let Some(a_list) = allowed
                            && !a_list.contains(&am)
                        {
                            continue;
                        }
                        if am >= 0 && am != i32::from(la) {
                            continue;
                        }
                        let ang_pref = if la == 0 { 4.0 * PI } else { 4.0 * PI / 3.0 };
                        let k_shift = if la == 0 { 2 } else { 4 };
                        for pa in &sa.primitives {
                            let na = if la == 0 {
                                cartesian_normalization(pa.exponent, 0, 0, 0)
                            } else {
                                cartesian_normalization(pa.exponent, 1, 0, 0)
                            };
                            for pb in &sb.primitives {
                                let nb = if lb == 0 {
                                    cartesian_normalization(pb.exponent, 0, 0, 0)
                                } else {
                                    cartesian_normalization(pb.exponent, 1, 0, 0)
                                };
                                for term in &chan.terms {
                                    val += pa.coefficient
                                        * pb.coefficient
                                        * na
                                        * nb
                                        * ang_pref
                                        * term.coefficient
                                        * radial_int(
                                            term.r_power + k_shift,
                                            pa.exponent + pb.exponent + term.exponent,
                                        );
                                }
                            }
                        }
                    }
                    for m in 0..nfa {
                        mat.set(off_a + m, off_b + m, val);
                    }
                }
            }
            mat
        };

        let parse_mat = |val: &serde_json::Value, key: &str| -> Matrix64 {
            let rows_v = val[key].as_array().expect(key);
            let mut m = Matrix64::zeros(n, n);
            for (r, rv) in rows_v.iter().enumerate() {
                for (c, cv) in rv.as_array().unwrap().iter().enumerate() {
                    m.set(r, c, cv.as_f64().unwrap());
                }
            }
            m
        };

        for &(label, filter) in &[
            ("all", None),
            ("local", Some(&[-1_i32][..])),
            ("local+s", Some(&[-1, 0][..])),
            ("local+s+p", Some(&[-1, 0, 1][..])),
        ] {
            let diag_str = job_runner::export_ecp_diag_json_with_channels(&deck, filter).unwrap();
            let diag: serde_json::Value = serde_json::from_str(&diag_str).unwrap();
            let v_openqc = parse_mat(&diag, "ecp_v_ecp");
            let v_ana = analytic_v(filter);
            let mut max_abs = 0.0_f64;
            for r in 0..n {
                for c in 0..n {
                    max_abs = max_abs.max((v_openqc.get(r, c) - v_ana.get(r, c)).abs());
                }
            }
            println!("CLI export [{label}] vs analytic V_ecp max_abs_diff = {max_abs:.3e} Eh");
            assert!(max_abs < 1.0e-12);
        }

        let diag_all: serde_json::Value =
            serde_json::from_str(&job_runner::export_ecp_diag_json(&deck).unwrap()).unwrap();
        let s_mat = parse_mat(&diag_all, "overlap_s");
        let t_mat = parse_mat(&diag_all, "kinetic_t");
        let vne_mat = parse_mat(&diag_all, "nuclear_v_ne");
        let v_ana = analytic_v(None);
        let mut h_ana = Matrix64::zeros(n, n);
        for r in 0..n {
            for c in 0..n {
                h_ana.set(r, c, t_mat.get(r, c) + vne_mat.get(r, c) + v_ana.get(r, c));
            }
        }
        let orth = s_mat.build_orthogonalizer(1.0e-10).unwrap();
        let h_ana_orth = orth
            .x
            .transpose()
            .matmul(&h_ana)
            .unwrap()
            .matmul(&orth.x)
            .unwrap();
        let eig_analytic = h_ana_orth.symmetric_eigh().unwrap().eigenvalues;

        let eig_openqc: Vec<f64> = diag_all["h_with_ecp_eigenvalues"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();

        let ref_path = root.join("validation/reference/ecp_diag_i_lanl2dz.json");
        let ref_json: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(ref_path).unwrap()).unwrap();
        let eig_pyscf: Vec<f64> = ref_json["reference_value"]["h_with_ecp_eigenvalues"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();

        let diff_openqc_ana: f64 = eig_openqc
            .iter()
            .zip(eig_analytic.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        let diff_pyscf_ana: f64 = eig_pyscf
            .iter()
            .zip(eig_analytic.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);

        println!("I/LANL2DZ eig_analytic: {eig_analytic:.6?}");
        println!("I/LANL2DZ eig_openqc:   {eig_openqc:.6?}");
        println!("I/LANL2DZ eig_pyscf:    {eig_pyscf:.6?}");
        println!(
            "max|OpenQC - analytic| = {diff_openqc_ana:.3e} Eh; max|PySCF - analytic| = {diff_pyscf_ana:.3e} Eh"
        );
        assert!(
            diff_openqc_ana < 1.0e-10,
            "OpenQC eigenvalues disagree with analytic: {diff_openqc_ana:.3e}"
        );
    }

    #[test]
    fn validation_report_has_equal_table_columns() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let text = fs::read_to_string(root.join("validation/report.md"))
            .expect("read validation/report.md");
        let mut expected: Option<usize> = None;
        for (idx, line) in text.lines().enumerate() {
            let s = line.trim();
            if !(s.starts_with('|') && s.ends_with('|')) {
                expected = None;
                continue;
            }
            let inner = &s[1..s.len() - 1];
            let mut cols = 1usize;
            let bytes = inner.as_bytes();
            let mut i = 0usize;
            while i < bytes.len() {
                if bytes[i] == b'\\' && i + 1 < bytes.len() {
                    i += 2;
                    continue;
                }
                if bytes[i] == b'|' {
                    cols += 1;
                }
                i += 1;
            }
            if let Some(exp) = expected {
                assert_eq!(
                    cols,
                    exp,
                    "validation/report.md:{} has {} columns, expected {}: {}",
                    idx + 1,
                    cols,
                    exp,
                    s
                );
            } else {
                expected = Some(cols);
            }
        }
    }

    #[test]
    fn compare_property_nmr_iso_ppm_rejects_bad_inputs_and_computes_max_diff() {
        let ref_ok = serde_json::json!([330.0, 31.0, 31.0]);
        let good = serde_json::json!({
            "nmr": {
                "is_giao": true,
                "atom_shieldings": [
                    { "isotropic_ppm": 330.02 },
                    { "isotropic_ppm": 30.99 },
                    { "isotropic_ppm": 31.04 }
                ]
            }
        });
        let (diff, _, _) = compare_property("nmr_iso_ppm", &ref_ok, 0.0, &good).unwrap();
        assert!((diff - 0.04).abs() < 1e-12);

        // Missing nmr object
        assert!(compare_property("nmr_iso_ppm", &ref_ok, 0.0, &serde_json::json!({})).is_err());
        // Empty actual array
        let empty = serde_json::json!({ "nmr": { "atom_shieldings": [] } });
        assert!(compare_property("nmr_iso_ppm", &ref_ok, 0.0, &empty).is_err());
        // Empty reference array
        assert!(compare_property("nmr_iso_ppm", &serde_json::json!([]), 0.0, &good).is_err());
        // Length mismatch
        let short = serde_json::json!({
            "nmr": {
                "atom_shieldings": [
                    { "isotropic_ppm": 330.0 },
                    { "isotropic_ppm": 31.0 }
                ]
            }
        });
        assert!(compare_property("nmr_iso_ppm", &ref_ok, 0.0, &short).is_err());
        // Missing/non-numeric isotropic_ppm (NaN/null)
        let null_val = serde_json::json!({
            "nmr": {
                "atom_shieldings": [
                    { "isotropic_ppm": null },
                    { "isotropic_ppm": 31.0 },
                    { "isotropic_ppm": 31.0 }
                ]
            }
        });
        assert!(compare_property("nmr_iso_ppm", &ref_ok, 0.0, &null_val).is_err());
    }

    #[test]
    fn compare_property_dispersion_grad_rejects_bad_inputs_and_computes_max_diff() {
        let ref_g = serde_json::json!([[0.0, 0.0, -2.0e-6], [0.0, 1.0e-6, 1.0e-6],]);
        let good = serde_json::json!({
            "dispersion_gradient_ha_per_bohr": [
                [0.0, 0.0, -2.0e-6 + 5.0e-11],
                [0.0, 1.0e-6, 1.0e-6],
            ]
        });
        let (diff, _, _) =
            compare_property("dispersion_grad_max_ha_bohr", &ref_g, 0.0, &good).unwrap();
        assert!((diff - 5.0e-11).abs() < 1.0e-15);

        assert!(
            compare_property(
                "dispersion_grad_max_ha_bohr",
                &ref_g,
                0.0,
                &serde_json::json!({})
            )
            .is_err()
        );
        assert!(
            compare_property(
                "dispersion_grad_max_ha_bohr",
                &serde_json::json!([]),
                0.0,
                &good
            )
            .is_err()
        );
        let short = serde_json::json!({
            "dispersion_gradient_ha_per_bohr": [[0.0, 0.0, -2.0e-6]]
        });
        assert!(compare_property("dispersion_grad_max_ha_bohr", &ref_g, 0.0, &short).is_err());
        let bad_val = serde_json::json!({
            "dispersion_gradient_ha_per_bohr": [
                [0.0, null, -2.0e-6],
                [0.0, 1.0e-6, 1.0e-6],
            ]
        });
        assert!(compare_property("dispersion_grad_max_ha_bohr", &ref_g, 0.0, &bad_val).is_err());
    }
}
