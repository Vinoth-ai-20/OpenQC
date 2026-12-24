//! Runtime FFI binding to the optional `s-dftd3` shared library (`include/s-dftd3.h`).
//!
//! All `unsafe` calls to `s-dftd3` are isolated here behind a `Mutex`, with every
//! handle released in `Drop` and every error object checked immediately after each call.

use std::env;
use std::ffi::{CStr, CString, c_char, c_double, c_int, c_void};
use std::path::PathBuf;
use std::sync::Mutex;

use quantum_types::{EngineError, Result};

use crate::dynlib::DynamicLib;
use crate::{DampingScheme, DispersionBackend, DispersionOutput};

type Dftd3Error = *mut c_void;
type Dftd3Structure = *mut c_void;
type Dftd3Model = *mut c_void;
type Dftd3Param = *mut c_void;

type FnGetVersion = unsafe extern "C" fn() -> c_int;
type FnNewError = unsafe extern "C" fn() -> Dftd3Error;
type FnCheckError = unsafe extern "C" fn(Dftd3Error) -> c_int;
type FnGetError = unsafe extern "C" fn(Dftd3Error, *mut c_char, *const c_int);
type FnDeleteError = unsafe extern "C" fn(*mut Dftd3Error);
type FnNewStructure = unsafe extern "C" fn(
    Dftd3Error,
    c_int,
    *const c_int,
    *const c_double,
    *const c_double,
    *const bool,
) -> Dftd3Structure;
type FnDeleteStructure = unsafe extern "C" fn(*mut Dftd3Structure);
type FnNewD3Model = unsafe extern "C" fn(Dftd3Error, Dftd3Structure) -> Dftd3Model;
type FnDeleteModel = unsafe extern "C" fn(*mut Dftd3Model);
type FnLoadRationalDamping = unsafe extern "C" fn(Dftd3Error, *mut c_char, bool) -> Dftd3Param;
type FnLoadZeroDamping = unsafe extern "C" fn(Dftd3Error, *mut c_char, bool) -> Dftd3Param;
type FnDeleteParam = unsafe extern "C" fn(*mut Dftd3Param);
type FnGetDispersion = unsafe extern "C" fn(
    Dftd3Error,
    Dftd3Structure,
    Dftd3Model,
    Dftd3Param,
    *mut c_double,
    *mut c_double,
    *mut c_double,
);

struct SDftd3Api {
    _lib: DynamicLib,
    get_version: FnGetVersion,
    new_error: FnNewError,
    check_error: FnCheckError,
    get_error: FnGetError,
    delete_error: FnDeleteError,
    new_structure: FnNewStructure,
    delete_structure: FnDeleteStructure,
    new_d3_model: FnNewD3Model,
    delete_model: FnDeleteModel,
    load_rational_damping: FnLoadRationalDamping,
    load_zero_damping: FnLoadZeroDamping,
    delete_param: FnDeleteParam,
    get_dispersion: FnGetDispersion,
}

// SAFETY: Every call into `SDftd3Api` is serialized by `Mutex<SDftd3Api>` in `SDftd3Backend`.
unsafe impl Send for SDftd3Api {}

impl SDftd3Api {
    fn load_from(candidate: &str) -> Option<Self> {
        let lib = DynamicLib::open(candidate)?;
        // SAFETY: Signatures match `include/s-dftd3.h` (simple-dftd3 v1.7.0).
        unsafe {
            Some(Self {
                get_version: lib.symbol("dftd3_get_version")?,
                new_error: lib.symbol("dftd3_new_error")?,
                check_error: lib.symbol("dftd3_check_error")?,
                get_error: lib.symbol("dftd3_get_error")?,
                delete_error: lib.symbol("dftd3_delete_error")?,
                new_structure: lib.symbol("dftd3_new_structure")?,
                delete_structure: lib.symbol("dftd3_delete_structure")?,
                new_d3_model: lib.symbol("dftd3_new_d3_model")?,
                delete_model: lib.symbol("dftd3_delete_model")?,
                load_rational_damping: lib.symbol("dftd3_load_rational_damping")?,
                load_zero_damping: lib.symbol("dftd3_load_zero_damping")?,
                delete_param: lib.symbol("dftd3_delete_param")?,
                get_dispersion: lib.symbol("dftd3_get_dispersion")?,
                _lib: lib,
            })
        }
    }

    fn version_string(&self) -> String {
        // SAFETY: `dftd3_get_version` takes no arguments and returns major*10000 + minor*100 + patch.
        let v = unsafe { (self.get_version)() };
        if v <= 0 {
            "unknown".to_string()
        } else {
            let maj = v / 10_000;
            let min = (v % 10_000) / 100;
            let pat = v % 100;
            format!("{maj}.{min}.{pat}")
        }
    }

    fn check_err(&self, err: Dftd3Error, context: &str) -> Result<()> {
        // SAFETY: `err` is a live handle returned by `dftd3_new_error`.
        let status = unsafe { (self.check_error)(err) };
        if status == 0 {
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
            .unwrap_or_else(|_| {
                let end = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
                String::from_utf8_lossy(&buf[..end]).trim().to_string()
            });
        let msg = if msg.is_empty() {
            format!("s-dftd3 error status {status}")
        } else {
            msg
        };
        Err(EngineError::UnsupportedFeature(format!(
            "s-dftd3 failed in {context}: {msg}"
        )))
    }
}

struct ErrorGuard<'a> {
    api: &'a SDftd3Api,
    ptr: Dftd3Error,
}
impl Drop for ErrorGuard<'_> {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            // SAFETY: `self.ptr` was created by `dftd3_new_error` and is deleted once.
            unsafe { (self.api.delete_error)(&mut self.ptr) };
        }
    }
}

struct StructureGuard<'a> {
    api: &'a SDftd3Api,
    ptr: Dftd3Structure,
}
impl Drop for StructureGuard<'_> {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            // SAFETY: `self.ptr` was created by `dftd3_new_structure` and is deleted once.
            unsafe { (self.api.delete_structure)(&mut self.ptr) };
        }
    }
}

struct ModelGuard<'a> {
    api: &'a SDftd3Api,
    ptr: Dftd3Model,
}
impl Drop for ModelGuard<'_> {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            // SAFETY: `self.ptr` was created by `dftd3_new_d3_model` and is deleted once.
            unsafe { (self.api.delete_model)(&mut self.ptr) };
        }
    }
}

struct ParamGuard<'a> {
    api: &'a SDftd3Api,
    ptr: Dftd3Param,
}
impl Drop for ParamGuard<'_> {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            // SAFETY: `self.ptr` was created by `dftd3_load_*_damping` and is deleted once.
            unsafe { (self.api.delete_param)(&mut self.ptr) };
        }
    }
}

/// Platform shared-library filenames verified against conda-forge `simple-dftd3` 1.7.0 packages.
#[cfg(target_os = "windows")]
pub const PLATFORM_LIB_NAMES: &[&str] = &["libs-dftd3-1.dll"];
#[cfg(target_os = "linux")]
pub const PLATFORM_LIB_NAMES: &[&str] = &["libs-dftd3.so.1", "libs-dftd3.so"];
#[cfg(target_os = "macos")]
pub const PLATFORM_LIB_NAMES: &[&str] = &["libs-dftd3.1.dylib", "libs-dftd3.dylib"];
#[cfg(not(any(target_os = "windows", target_os = "linux", target_os = "macos")))]
pub const PLATFORM_LIB_NAMES: &[&str] = &["libs-dftd3.so.1", "libs-dftd3.so"];

/// Return the ordered list of candidate paths/names searched for `s-dftd3`.
#[must_use]
pub fn library_search_candidates() -> Vec<String> {
    let mut cands = Vec::new();
    // 1. Explicit env var override.
    if let Ok(explicit) = env::var("OPENQC_DFTD3_LIB") {
        let trimmed = explicit.trim();
        if !trimmed.is_empty() {
            cands.push(trimmed.to_string());
        }
    }
    // 2. Directory of the running executable.
    if let Ok(exe) = env::current_exe()
        && let Some(dir) = exe.parent()
    {
        for name in PLATFORM_LIB_NAMES {
            let p: PathBuf = dir.join(name);
            cands.push(p.to_string_lossy().into_owned());
        }
    }
    // 3. CONDA_PREFIX (Windows: Library\bin, Unix: lib).
    if let Ok(prefix) = env::var("CONDA_PREFIX") {
        let base = PathBuf::from(prefix);
        let sub = if cfg!(target_os = "windows") {
            base.join("Library").join("bin")
        } else {
            base.join("lib")
        };
        for name in PLATFORM_LIB_NAMES {
            cands.push(sub.join(name).to_string_lossy().into_owned());
        }
    }
    // 4. System loader names.
    for name in PLATFORM_LIB_NAMES {
        cands.push((*name).to_string());
    }
    cands
}

/// Clear `UnsupportedFeature` message explaining how to install the optional `s-dftd3` library.
#[must_use]
pub fn not_found_error() -> EngineError {
    EngineError::UnsupportedFeature(
        "s-dftd3 shared library not found (required for EmpiricalDispersion=GD3/GD3BJ). \
Install options:\n  \
1) conda-forge: `conda install -c conda-forge simple-dftd3`\n  \
2) Build from source with meson: https://github.com/dftd3/simple-dftd3\n  \
3) Set OPENQC_DFTD3_LIB to the full path of libs-dftd3.so.1 (Linux) or libs-dftd3-1.dll (Windows)."
            .to_string(),
    )
}

/// Runtime metadata returned by [`probe_sdftd3`].
#[derive(Debug, Clone)]
pub struct SDftd3Info {
    pub path: String,
    pub version: String,
}

/// Probe whether `s-dftd3` can be loaded right now without erroring.
#[must_use]
pub fn probe_sdftd3() -> Option<SDftd3Info> {
    SDftd3Backend::try_load().ok().map(|b| SDftd3Info {
        path: b.path.clone(),
        version: b.version.clone(),
    })
}

/// Runtime-loaded `s-dftd3` backend (LGPL-3.0-or-later, optional, never redistributed).
pub struct SDftd3Backend {
    api: Mutex<SDftd3Api>,
    path: String,
    version: String,
}

impl SDftd3Backend {
    /// Attempt to load `s-dftd3` using the documented search order.
    pub fn try_load() -> Result<Self> {
        for cand in library_search_candidates() {
            if let Some(api) = SDftd3Api::load_from(&cand) {
                let version = api.version_string();
                return Ok(Self {
                    api: Mutex::new(api),
                    path: cand,
                    version,
                });
            }
        }
        Err(not_found_error())
    }
}

impl DispersionBackend for SDftd3Backend {
    fn library_version(&self) -> &str {
        &self.version
    }

    fn library_path(&self) -> Option<&str> {
        Some(&self.path)
    }

    fn energy_and_gradient(
        &self,
        numbers: &[i32],
        positions_bohr: &[[f64; 3]],
        method_name: &str,
        damping: DampingScheme,
    ) -> Result<DispersionOutput> {
        if numbers.len() != positions_bohr.len() || numbers.is_empty() {
            return Err(EngineError::InvalidGeometry(
                "dispersion input must have non-empty matching atomic numbers and coordinates"
                    .into(),
            ));
        }
        let natoms = numbers.len() as c_int;
        let flat_pos: Vec<c_double> = positions_bohr
            .iter()
            .flat_map(|p| [p[0], p[1], p[2]])
            .collect();
        let method_c = CString::new(method_name.trim().to_ascii_lowercase()).map_err(|_| {
            EngineError::UnsupportedFeature(format!(
                "invalid functional name '{method_name}' for s-dftd3"
            ))
        })?;
        let mut method_bytes = method_c.into_bytes_with_nul();

        let api = self
            .api
            .lock()
            .map_err(|_| EngineError::Numerical("s-dftd3 mutex poisoned".into()))?;

        // SAFETY: `dftd3_new_error` allocates an opaque error handle freed by `ErrorGuard`.
        let err = ErrorGuard {
            api: &api,
            ptr: unsafe { (api.new_error)() },
        };
        if err.ptr.is_null() {
            return Err(EngineError::Numerical(
                "s-dftd3 failed to allocate error handle".into(),
            ));
        }

        // SAFETY: `numbers` has `natoms` entries, `flat_pos` has `3 * natoms` entries;
        // `lattice` and `periodic` are null for non-periodic molecules.
        let mol = StructureGuard {
            api: &api,
            ptr: unsafe {
                (api.new_structure)(
                    err.ptr,
                    natoms,
                    numbers.as_ptr(),
                    flat_pos.as_ptr(),
                    std::ptr::null(),
                    std::ptr::null(),
                )
            },
        };
        api.check_err(err.ptr, "dftd3_new_structure")?;

        // SAFETY: `mol.ptr` and `err.ptr` are live handles.
        let model = ModelGuard {
            api: &api,
            ptr: unsafe { (api.new_d3_model)(err.ptr, mol.ptr) },
        };
        api.check_err(err.ptr, "dftd3_new_d3_model")?;

        let atm = damping.is_atm();
        let param_ptr = match damping {
            DampingScheme::RationalBj | DampingScheme::RationalBjAtm => {
                // SAFETY: `method_bytes` is mutable NUL-terminated C string; `err.ptr` is live.
                unsafe {
                    (api.load_rational_damping)(
                        err.ptr,
                        method_bytes.as_mut_ptr().cast::<c_char>(),
                        atm,
                    )
                }
            }
            DampingScheme::Zero | DampingScheme::ZeroAtm => {
                // SAFETY: `method_bytes` is mutable NUL-terminated C string; `err.ptr` is live.
                unsafe {
                    (api.load_zero_damping)(
                        err.ptr,
                        method_bytes.as_mut_ptr().cast::<c_char>(),
                        atm,
                    )
                }
            }
        };
        let param = ParamGuard {
            api: &api,
            ptr: param_ptr,
        };
        if let Err(e) = api.check_err(err.ptr, "dftd3_load_*_damping") {
            return Err(EngineError::UnsupportedFeature(format!(
                "no s-dftd3 {} parameters for functional '{method_name}': {e}",
                damping.label()
            )));
        }

        let mut energy: c_double = 0.0;
        let mut grad_flat = vec![0.0_f64; numbers.len() * 3];
        let mut sigma = [0.0_f64; 9];
        // SAFETY: `mol`, `model`, `param`, `err` are live; `grad_flat` has `3 * natoms` doubles;
        // `sigma` has 9 doubles (`3x3`). Passing a live buffer avoids gfortran optional-arg quirks.
        unsafe {
            (api.get_dispersion)(
                err.ptr,
                mol.ptr,
                model.ptr,
                param.ptr,
                &mut energy,
                grad_flat.as_mut_ptr(),
                sigma.as_mut_ptr(),
            );
        }
        api.check_err(err.ptr, "dftd3_get_dispersion")?;

        let gradient_ha_per_bohr: Vec<[f64; 3]> = grad_flat.as_chunks::<3>().0.to_vec();

        Ok(DispersionOutput {
            energy_ha: energy,
            gradient_ha_per_bohr,
            library_version: self.version.clone(),
            damping,
            method_name: method_name.to_string(),
        })
    }
}
