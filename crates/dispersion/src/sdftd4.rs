//! Runtime FFI binding to the optional `dftd4` (`s-dftd4`) shared library (`include/dftd4.h`).
//!
//! All `unsafe` calls to `dftd4` are isolated here behind a `Mutex`, with every handle
//! released in `Drop` and every error object checked immediately after each call.
//! `dftd4` is licensed under `LGPL-3.0-or-later`, loaded dynamically at runtime via
//! `OPENQC_DFTD4_LIB` / `CONDA_PREFIX` / system loader, and is never bundled with OpenQC.

use std::env;
use std::ffi::{CStr, CString, c_char, c_double, c_int, c_void};
use std::path::PathBuf;
use std::sync::Mutex;

use quantum_types::{EngineError, Result};

use crate::dynlib::DynamicLib;

type Dftd4Error = *mut c_void;
type Dftd4Structure = *mut c_void;
type Dftd4Model = *mut c_void;
type Dftd4Param = *mut c_void;

type FnGetVersion = unsafe extern "C" fn() -> c_int;
type FnNewError = unsafe extern "C" fn() -> Dftd4Error;
type FnCheckError = unsafe extern "C" fn(Dftd4Error) -> c_int;
type FnGetError = unsafe extern "C" fn(Dftd4Error, *mut c_char, *const c_int);
type FnDeleteError = unsafe extern "C" fn(*mut Dftd4Error);
type FnNewStructure = unsafe extern "C" fn(
    Dftd4Error,
    c_int,
    *const c_int,
    *const c_double,
    *const c_double,
    *const c_double,
    *const bool,
) -> Dftd4Structure;
type FnDeleteStructure = unsafe extern "C" fn(*mut Dftd4Structure);
type FnNewD4Model = unsafe extern "C" fn(Dftd4Error, Dftd4Structure) -> Dftd4Model;
type FnNewD4sModel = unsafe extern "C" fn(Dftd4Error, Dftd4Structure) -> Dftd4Model;
type FnDeleteModel = unsafe extern "C" fn(*mut Dftd4Model);
type FnLoadRationalDamping = unsafe extern "C" fn(Dftd4Error, *mut c_char, bool) -> Dftd4Param;
type FnDeleteParam = unsafe extern "C" fn(*mut Dftd4Param);
type FnGetDispersion = unsafe extern "C" fn(
    Dftd4Error,
    Dftd4Structure,
    Dftd4Model,
    Dftd4Param,
    *mut c_double,
    *mut c_double,
    *mut c_double,
);

/// Supported D4 model variants.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum D4Variant {
    /// Standard Grimme D4(BJ)-ATM (`dftd4_new_d4_model`, `mbd = true`).
    D4Atm,
    /// Two-body-only D4(BJ) (`dftd4_new_d4_model`, `mbd = false`).
    D4TwoBody,
    /// D4S variant (`dftd4_new_d4s_model`, `mbd = true`).
    D4s,
}

impl D4Variant {
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::D4Atm => "D4",
            Self::D4TwoBody => "D4(2B)",
            Self::D4s => "D4S",
        }
    }

    #[must_use]
    pub const fn mbd(self) -> bool {
        !matches!(self, Self::D4TwoBody)
    }
}

/// Platform-standard shared library filenames for `dftd4` (`conda-forge`).
#[cfg(target_os = "windows")]
pub const D4_PLATFORM_LIB_NAMES: &[&str] = &["libdftd4-4.dll", "libdftd4.dll", "dftd4.dll"];
#[cfg(target_os = "linux")]
pub const D4_PLATFORM_LIB_NAMES: &[&str] = &["libdftd4.so.4", "libdftd4.so.3", "libdftd4.so"];
#[cfg(target_os = "macos")]
pub const D4_PLATFORM_LIB_NAMES: &[&str] =
    &["libdftd4.4.dylib", "libdftd4.3.dylib", "libdftd4.dylib"];
#[cfg(not(any(target_os = "windows", target_os = "linux", target_os = "macos")))]
pub const D4_PLATFORM_LIB_NAMES: &[&str] = &["libdftd4.so"];

/// Metadata returned when probing for `dftd4`.
#[derive(Debug, Clone)]
pub struct Dftd4Info {
    pub path: String,
    pub version: String,
}

struct Dftd4Api {
    _lib: DynamicLib,
    get_version: FnGetVersion,
    new_error: FnNewError,
    check_error: FnCheckError,
    get_error: FnGetError,
    delete_error: FnDeleteError,
    new_structure: FnNewStructure,
    delete_structure: FnDeleteStructure,
    new_d4_model: FnNewD4Model,
    new_d4s_model: Option<FnNewD4sModel>,
    delete_model: FnDeleteModel,
    load_rational_damping: FnLoadRationalDamping,
    delete_param: FnDeleteParam,
    get_dispersion: FnGetDispersion,
}

// SAFETY: Every call into `Dftd4Api` is serialized by `Mutex<Dftd4Api>` in `Dftd4Backend`.
unsafe impl Send for Dftd4Api {}

impl Dftd4Api {
    fn load_from(candidate: &str) -> Option<Self> {
        let lib = DynamicLib::open(candidate)?;
        // SAFETY: Signatures match `include/dftd4.h` (dftd4 v4.3.1).
        unsafe {
            Some(Self {
                get_version: lib.symbol("dftd4_get_version")?,
                new_error: lib.symbol("dftd4_new_error")?,
                check_error: lib.symbol("dftd4_check_error")?,
                get_error: lib.symbol("dftd4_get_error")?,
                delete_error: lib.symbol("dftd4_delete_error")?,
                new_structure: lib.symbol("dftd4_new_structure")?,
                delete_structure: lib.symbol("dftd4_delete_structure")?,
                new_d4_model: lib.symbol("dftd4_new_d4_model")?,
                new_d4s_model: lib.symbol("dftd4_new_d4s_model"),
                delete_model: lib.symbol("dftd4_delete_model")?,
                load_rational_damping: lib.symbol("dftd4_load_rational_damping")?,
                delete_param: lib.symbol("dftd4_delete_param")?,
                get_dispersion: lib.symbol("dftd4_get_dispersion")?,
                _lib: lib,
            })
        }
    }

    fn version_string(&self) -> String {
        // SAFETY: `dftd4_get_version` takes no arguments and returns major*10000 + minor*100 + patch.
        let v = unsafe { (self.get_version)() };
        if v <= 0 {
            "unknown".to_string()
        } else {
            format!("{}.{}.{}", v / 10_000, (v % 10_000) / 100, v % 100)
        }
    }

    fn check_err(&self, err: Dftd4Error, context: &str) -> Result<()> {
        // SAFETY: `err` is a live handle returned by `dftd4_new_error`.
        if unsafe { (self.check_error)(err) } == 0 {
            return Ok(());
        }
        let mut buf = vec![0u8; 512];
        let buflen = buf.len() as c_int;
        // SAFETY: `buf` has capacity `buflen` and `err` is live.
        unsafe {
            (self.get_error)(err, buf.as_mut_ptr().cast::<c_char>(), &buflen);
        }
        let msg = CStr::from_bytes_until_nul(&buf)
            .map(|c| c.to_string_lossy().trim().to_string())
            .unwrap_or_else(|_| "unknown dftd4 error".to_string());
        Err(EngineError::UnsupportedFeature(format!(
            "dftd4 error in {context}: {msg}"
        )))
    }
}

/// Search candidates for `dftd4`: `OPENQC_DFTD4_LIB`, executable dir, `CONDA_PREFIX`, system names.
#[must_use]
pub fn d4_library_search_candidates() -> Vec<String> {
    let mut out = Vec::new();
    if let Ok(explicit) = env::var("OPENQC_DFTD4_LIB") {
        let trimmed = explicit.trim();
        if !trimmed.is_empty() {
            out.push(trimmed.to_string());
        }
    }
    if let Ok(exe) = env::current_exe()
        && let Some(dir) = exe.parent()
    {
        for name in D4_PLATFORM_LIB_NAMES {
            out.push(dir.join(name).to_string_lossy().into_owned());
        }
    }
    if let Ok(conda) = env::var("CONDA_PREFIX") {
        let base = PathBuf::from(conda);
        for sub in ["Library/bin", "lib"] {
            for name in D4_PLATFORM_LIB_NAMES {
                out.push(base.join(sub).join(name).to_string_lossy().into_owned());
            }
        }
    }
    for name in D4_PLATFORM_LIB_NAMES {
        out.push((*name).to_string());
    }
    out
}

/// Clear, actionable error when `dftd4` cannot be found at runtime.
#[must_use]
pub fn d4_not_found_error() -> EngineError {
    EngineError::UnsupportedFeature(
        "dftd4 shared library not found (D4 empirical dispersion requires optional runtime \
         dftd4, LGPL-3.0-or-later, not bundled with OpenQC).\n\
         Install via conda-forge: `conda install -c conda-forge dftd4`\n\
         Then set OPENQC_DFTD4_LIB to the full path of libdftd4-4.dll / libdftd4.so.4, \
         or run inside that conda environment. Check with: `openqc dispersion-info`"
            .to_string(),
    )
}

/// Map an OpenQC method/functional name to its `dftd4` damping key.
pub fn map_functional_for_dftd4(method: &str) -> Result<&'static str> {
    let key = method
        .trim()
        .to_ascii_lowercase()
        .replace([' ', '_'], "")
        .trim_end_matches("-d4")
        .trim_end_matches("-d4s")
        .to_string();
    let mapped = match key.as_str() {
        "b3lyp" | "rb3lyp" | "ub3lyp" | "b3lyp5" => "b3lyp",
        "pbe" | "rpbe" | "upbe" | "pbepbe" => "pbe",
        "pbe0" | "rpbe0" | "upbe0" | "pbe1pbe" => "pbe0",
        "blyp" | "rblyp" | "ublyp" => "blyp",
        "tpss" | "rtpss" | "utpss" | "tpsstpss" => "tpss",
        "m062x" | "m06-2x" | "rm062x" | "rm06-2x" | "um062x" | "um06-2x" => "m062x",
        "hf" | "rhf" | "uhf" | "rohf" => "hf",
        "scan" | "rscan" => "scan",
        "r2scan" => "r2scan",
        "revpbe" => "revpbe",
        "camb3lyp" | "cam-b3lyp" => "cam-b3lyp",
        "wb97x" => "wb97x",
        "m06l" | "m06-l" => "m06l",
        _ => {
            return Err(EngineError::UnsupportedFeature(format!(
                "no dftd4 parameter mapping for functional '{method}'"
            )));
        }
    };
    Ok(mapped)
}

/// Probe for `dftd4` availability without failing.
#[must_use]
pub fn probe_dftd4() -> Option<Dftd4Info> {
    Dftd4Backend::try_load().ok().map(|b| Dftd4Info {
        path: b.path,
        version: b.version,
    })
}

/// Result of a D4 dispersion energy and gradient call (atomic units).
#[derive(Debug, Clone)]
pub struct D4Output {
    pub energy_ha: f64,
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
    pub library_version: String,
    pub variant: D4Variant,
    pub method_name: String,
}

/// Live runtime-loaded `dftd4` backend.
pub struct Dftd4Backend {
    api: Mutex<Dftd4Api>,
    version: String,
    path: String,
}

impl Dftd4Backend {
    /// Attempt to load `dftd4` using [`d4_library_search_candidates`].
    pub fn try_load() -> Result<Self> {
        for cand in d4_library_search_candidates() {
            if let Some(api) = Dftd4Api::load_from(&cand) {
                let version = api.version_string();
                return Ok(Self {
                    api: Mutex::new(api),
                    version,
                    path: cand,
                });
            }
        }
        Err(d4_not_found_error())
    }

    #[must_use]
    pub fn library_version(&self) -> &str {
        &self.version
    }

    #[must_use]
    pub fn library_path(&self) -> &str {
        &self.path
    }

    /// Evaluate D4 energy (Eh) and gradient (Eh/bohr) for the given real atoms (in Bohr) and net charge.
    pub fn energy_and_gradient(
        &self,
        numbers: &[i32],
        positions_bohr: &[[f64; 3]],
        charge: f64,
        method_name: &str,
        variant: D4Variant,
    ) -> Result<D4Output> {
        if numbers.is_empty() || numbers.len() != positions_bohr.len() {
            return Err(EngineError::InvalidGeometry(
                "dftd4 requires non-empty matching atomic numbers and positions".into(),
            ));
        }
        let mapped = map_functional_for_dftd4(method_name)?;
        let c_method = CString::new(mapped)
            .map_err(|_| EngineError::UnsupportedFeature("invalid dftd4 method name".into()))?;
        let natoms = numbers.len();
        let mut flat_pos = Vec::with_capacity(natoms * 3);
        for p in positions_bohr {
            flat_pos.extend_from_slice(p);
        }

        let api = self
            .api
            .lock()
            .map_err(|_| EngineError::Numerical("dftd4 mutex poisoned".into()))?;

        // SAFETY: All handles are allocated from `api`, checked immediately, and deleted before return.
        unsafe {
            let mut err = (api.new_error)();
            if err.is_null() {
                return Err(EngineError::Numerical(
                    "dftd4_new_error returned null".into(),
                ));
            }
            let mut mol = (api.new_structure)(
                err,
                natoms as c_int,
                numbers.as_ptr(),
                flat_pos.as_ptr(),
                &charge,
                std::ptr::null(),
                std::ptr::null(),
            );
            let res = (|| -> Result<D4Output> {
                api.check_err(err, "new_structure")?;
                if mol.is_null() {
                    return Err(EngineError::Numerical(
                        "dftd4_new_structure returned null".into(),
                    ));
                }
                let mut model = match variant {
                    D4Variant::D4s => {
                        let f = api.new_d4s_model.ok_or_else(|| {
                            EngineError::UnsupportedFeature(
                                "installed dftd4 library lacks dftd4_new_d4s_model".into(),
                            )
                        })?;
                        f(err, mol)
                    }
                    D4Variant::D4Atm | D4Variant::D4TwoBody => (api.new_d4_model)(err, mol),
                };
                let r2 = (|| -> Result<D4Output> {
                    api.check_err(err, "new_d4_model")?;
                    if model.is_null() {
                        return Err(EngineError::Numerical(
                            "dftd4_new_d4_model returned null".into(),
                        ));
                    }
                    let mut param = (api.load_rational_damping)(
                        err,
                        c_method.as_ptr().cast_mut(),
                        variant.mbd(),
                    );
                    let r3 = (|| -> Result<D4Output> {
                        api.check_err(err, "load_rational_damping")?;
                        if param.is_null() {
                            return Err(EngineError::UnsupportedFeature(format!(
                                "dftd4 has no {} parameters for '{mapped}'",
                                variant.label()
                            )));
                        }
                        let mut energy: c_double = 0.0;
                        let mut grad_flat = vec![0.0_f64; natoms * 3];
                        let mut sigma = [0.0_f64; 9];
                        (api.get_dispersion)(
                            err,
                            mol,
                            model,
                            param,
                            &mut energy,
                            grad_flat.as_mut_ptr(),
                            sigma.as_mut_ptr(),
                        );
                        api.check_err(err, "get_dispersion")?;
                        let gradient_ha_per_bohr = (0..natoms)
                            .map(|i| [grad_flat[3 * i], grad_flat[3 * i + 1], grad_flat[3 * i + 2]])
                            .collect();
                        Ok(D4Output {
                            energy_ha: energy,
                            gradient_ha_per_bohr,
                            library_version: self.version.clone(),
                            variant,
                            method_name: mapped.to_string(),
                        })
                    })();
                    if !param.is_null() {
                        (api.delete_param)(&mut param);
                    }
                    r3
                })();
                if !model.is_null() {
                    (api.delete_model)(&mut model);
                }
                r2
            })();
            if !mol.is_null() {
                (api.delete_structure)(&mut mol);
            }
            (api.delete_error)(&mut err);
            res
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn live_dftd4_water_energy_and_finite_difference_gradient() {
        let Ok(backend) = Dftd4Backend::try_load() else {
            eprintln!("skipping live dftd4 test: library not found");
            return;
        };
        let nums = [8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.22166],
            [0.0, 1.4309, -0.8866],
            [0.0, -1.4309, -0.8866],
        ];
        let out = backend
            .energy_and_gradient(&nums, &pos, 0.0, "b3lyp", D4Variant::D4Atm)
            .expect("d4 eval");
        eprintln!(
            "loaded dftd4 {} from {} -> E(D4) = {:.12} Eh",
            out.library_version,
            backend.library_path(),
            out.energy_ha
        );
        assert!(out.energy_ha < 0.0 && out.energy_ha.is_finite());

        let h = 1.0e-5;
        let mut max_err = 0.0_f64;
        for a in 0..nums.len() {
            for k in 0..3 {
                let mut pp = pos;
                let mut pm = pos;
                pp[a][k] += h;
                pm[a][k] -= h;
                let ep = backend
                    .energy_and_gradient(&nums, &pp, 0.0, "b3lyp", D4Variant::D4Atm)
                    .unwrap()
                    .energy_ha;
                let em = backend
                    .energy_and_gradient(&nums, &pm, 0.0, "b3lyp", D4Variant::D4Atm)
                    .unwrap()
                    .energy_ha;
                max_err =
                    max_err.max((out.gradient_ha_per_bohr[a][k] - (ep - em) / (2.0 * h)).abs());
            }
        }
        assert!(max_err < 1.0e-9, "dftd4 FD grad max_err={max_err:.3e}");
    }
}
