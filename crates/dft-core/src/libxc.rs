//! Optional runtime FFI backend for `libxc` (`include/xc.h`, v7.x).
//!
//! `libxc` is licensed under `MPL-2.0`, loaded dynamically at runtime via `OPENQC_LIBXC_LIB` /
//! `CONDA_PREFIX` / system loader, and is never bundled, linked, or distributed with OpenQC.
//! All `unsafe` FFI calls are isolated here.

use std::env;
use std::ffi::{CStr, CString, c_char, c_double, c_int, c_void};
use std::path::PathBuf;
use std::sync::{Mutex, OnceLock};

use quantum_types::{EngineError, Result};

use crate::dynlib::DynamicLib;
use crate::xc::{XcFunctionalSpec, XcPointOutput};

const XC_POLARIZED: c_int = 2;

const XC_FAMILY_LDA: c_int = 1;
const XC_FAMILY_GGA: c_int = 2;
const XC_FAMILY_MGGA: c_int = 4;
const XC_FAMILY_HYB_GGA: c_int = 32;
const XC_FAMILY_HYB_MGGA: c_int = 64;
const XC_FAMILY_HYB_LDA: c_int = 128;

const XC_FLAGS_HYB_CAM: c_int = 1 << 8;
const XC_FLAGS_VV10: c_int = 1 << 10;
const XC_FLAGS_NEEDS_LAPLACIAN: c_int = 1 << 15;

#[cfg(target_os = "windows")]
pub const LIBXC_PLATFORM_LIB_NAMES: &[&str] = &["xc.dll", "libxc.dll"];
#[cfg(target_os = "linux")]
pub const LIBXC_PLATFORM_LIB_NAMES: &[&str] = &["libxc.so.15", "libxc.so.12", "libxc.so"];
#[cfg(target_os = "macos")]
pub const LIBXC_PLATFORM_LIB_NAMES: &[&str] = &["libxc.15.dylib", "libxc.12.dylib", "libxc.dylib"];
#[cfg(not(any(target_os = "windows", target_os = "linux", target_os = "macos")))]
pub const LIBXC_PLATFORM_LIB_NAMES: &[&str] = &["libxc.so"];

/// Metadata returned when probing for `libxc`.
#[derive(Debug, Clone)]
pub struct LibxcInfo {
    pub path: String,
    pub version: String,
    pub n_functionals: usize,
}

/// Curated aliases for popular functionals exposed through the runtime `libxc` backend.
pub const LIBXC_ALIASES: &[(&str, &[(&str, f64)])] = &[
    ("SCAN", &[("mgga_x_scan", 1.0), ("mgga_c_scan", 1.0)]),
    ("r2SCAN", &[("mgga_x_r2scan", 1.0), ("mgga_c_r2scan", 1.0)]),
    ("CAM-B3LYP", &[("hyb_gga_xc_cam_b3lyp", 1.0)]),
    ("wB97X", &[("hyb_gga_xc_wb97x", 1.0)]),
    ("revPBE", &[("gga_x_pbe_r", 1.0), ("gga_c_pbe", 1.0)]),
    ("M06-L", &[("mgga_x_m06_l", 1.0), ("mgga_c_m06_l", 1.0)]),
];

type FnVersionString = unsafe extern "C" fn() -> *const c_char;
type FnNumberOfFunctionals = unsafe extern "C" fn() -> c_int;
type FnGetNumber = unsafe extern "C" fn(*const c_char) -> c_int;
type FnFuncAlloc = unsafe extern "C" fn() -> *mut c_void;
type FnFuncInit = unsafe extern "C" fn(*mut c_void, c_int, c_int) -> c_int;
type FnFuncEnd = unsafe extern "C" fn(*mut c_void);
type FnFuncFree = unsafe extern "C" fn(*mut c_void);
type FnFuncGetInfo = unsafe extern "C" fn(*const c_void) -> *const c_void;
type FnInfoGetFamily = unsafe extern "C" fn(*const c_void) -> c_int;
type FnInfoGetFlags = unsafe extern "C" fn(*const c_void) -> c_int;
type FnSetDensThreshold = unsafe extern "C" fn(*mut c_void, c_double);
type FnHybExxCoef = unsafe extern "C" fn(*const c_void) -> c_double;
type FnHybCamCoef =
    unsafe extern "C" fn(*const c_void, *mut c_double, *mut c_double, *mut c_double);
type FnLdaExcVxc =
    unsafe extern "C" fn(*const c_void, usize, *const c_double, *mut c_double, *mut c_double);
type FnGgaExcVxc = unsafe extern "C" fn(
    *const c_void,
    usize,
    *const c_double,
    *const c_double,
    *mut c_double,
    *mut c_double,
    *mut c_double,
);
type FnMggaExcVxc = unsafe extern "C" fn(
    *const c_void,
    usize,
    *const c_double,
    *const c_double,
    *const c_double,
    *const c_double,
    *mut c_double,
    *mut c_double,
    *mut c_double,
    *mut c_double,
    *mut c_double,
);

struct LibxcApi {
    _lib: DynamicLib,
    path: String,
    version: String,
    n_functionals: usize,
    get_number: FnGetNumber,
    func_alloc: FnFuncAlloc,
    func_init: FnFuncInit,
    func_end: FnFuncEnd,
    func_free: FnFuncFree,
    func_get_info: FnFuncGetInfo,
    info_get_family: FnInfoGetFamily,
    info_get_flags: FnInfoGetFlags,
    set_dens_threshold: FnSetDensThreshold,
    hyb_exx_coef: FnHybExxCoef,
    hyb_cam_coef: FnHybCamCoef,
    lda_exc_vxc: FnLdaExcVxc,
    gga_exc_vxc: FnGgaExcVxc,
    mgga_exc_vxc: FnMggaExcVxc,
}

// SAFETY: `LibxcApi` function pointers are immutable after load and `xc_func_type` instances
// are guarded by `Mutex` in `LibxcFunctional`.
unsafe impl Send for LibxcApi {}
unsafe impl Sync for LibxcApi {}

impl LibxcApi {
    fn load_from(candidate: &str) -> Option<Self> {
        let lib = DynamicLib::open(candidate)?;
        // SAFETY: Signatures match `include/xc.h` (libxc v7.2.2).
        unsafe {
            let ver_fn: FnVersionString = lib.symbol("xc_version_string")?;
            let nfunc_fn: FnNumberOfFunctionals = lib.symbol("xc_number_of_functionals")?;
            let v_ptr = ver_fn();
            let version = if v_ptr.is_null() {
                "unknown".to_string()
            } else {
                CStr::from_ptr(v_ptr).to_string_lossy().into_owned()
            };
            let n_functionals = nfunc_fn().max(0) as usize;
            Some(Self {
                path: candidate.to_string(),
                version,
                n_functionals,
                get_number: lib.symbol("xc_functional_get_number")?,
                func_alloc: lib.symbol("xc_func_alloc")?,
                func_init: lib.symbol("xc_func_init")?,
                func_end: lib.symbol("xc_func_end")?,
                func_free: lib.symbol("xc_func_free")?,
                func_get_info: lib.symbol("xc_func_get_info")?,
                info_get_family: lib.symbol("xc_func_info_get_family")?,
                info_get_flags: lib.symbol("xc_func_info_get_flags")?,
                set_dens_threshold: lib.symbol("xc_func_set_dens_threshold")?,
                hyb_exx_coef: lib.symbol("xc_hyb_exx_coef")?,
                hyb_cam_coef: lib.symbol("xc_hyb_cam_coef")?,
                lda_exc_vxc: lib.symbol("xc_lda_exc_vxc")?,
                gga_exc_vxc: lib.symbol("xc_gga_exc_vxc")?,
                mgga_exc_vxc: lib.symbol("xc_mgga_exc_vxc")?,
                _lib: lib,
            })
        }
    }
}

/// Candidate paths searched for `libxc`: `OPENQC_LIBXC_LIB`, exe dir, `CONDA_PREFIX`, system names.
#[must_use]
pub fn libxc_search_candidates() -> Vec<String> {
    let mut out = Vec::new();
    if let Ok(explicit) = env::var("OPENQC_LIBXC_LIB") {
        let t = explicit.trim();
        if !t.is_empty() {
            out.push(t.to_string());
        }
    }
    if let Ok(exe) = env::current_exe()
        && let Some(dir) = exe.parent()
    {
        for name in LIBXC_PLATFORM_LIB_NAMES {
            out.push(dir.join(name).to_string_lossy().into_owned());
        }
    }
    if let Ok(conda) = env::var("CONDA_PREFIX") {
        let base = PathBuf::from(conda);
        for sub in ["Library/bin", "lib"] {
            for name in LIBXC_PLATFORM_LIB_NAMES {
                out.push(base.join(sub).join(name).to_string_lossy().into_owned());
            }
        }
    }
    for name in LIBXC_PLATFORM_LIB_NAMES {
        out.push((*name).to_string());
    }
    out
}

fn global_libxc() -> Option<&'static LibxcApi> {
    static LIBXC: OnceLock<Option<LibxcApi>> = OnceLock::new();
    LIBXC
        .get_or_init(|| {
            for cand in libxc_search_candidates() {
                if let Some(api) = LibxcApi::load_from(&cand) {
                    return Some(api);
                }
            }
            None
        })
        .as_ref()
}

/// Probe `libxc` availability without failing.
#[must_use]
pub fn probe_libxc() -> Option<LibxcInfo> {
    global_libxc().map(|api| LibxcInfo {
        path: api.path.clone(),
        version: api.version.clone(),
        n_functionals: api.n_functionals,
    })
}

/// Resolve an alias or `libxc:<spec>` string into `(libxc_name, weight)` terms.
pub fn resolve_libxc_terms(spec: &str) -> Option<Vec<(&'static str, f64)>> {
    let raw = spec.trim();
    if let Some((_, terms)) = LIBXC_ALIASES
        .iter()
        .find(|(alias, _)| alias.eq_ignore_ascii_case(raw))
    {
        return Some(terms.to_vec());
    }
    None
}

struct LibxcTerm {
    handle: *mut c_void,
    family: c_int,
    weight: f64,
}

// SAFETY: Access is serialized through `Mutex<Vec<LibxcTerm>>` inside `LibxcFunctional`.
unsafe impl Send for LibxcTerm {}

impl LibxcTerm {
    fn drop_with(&mut self, api: &LibxcApi) {
        if !self.handle.is_null() {
            // SAFETY: Handle was allocated and initialized by `api`.
            unsafe {
                (api.func_end)(self.handle);
                (api.func_free)(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Runtime-loaded `libxc` XC functional (supports single or composite weighted combinations).
pub struct LibxcFunctional {
    api: &'static LibxcApi,
    display_name: String,
    terms: Mutex<Vec<LibxcTerm>>,
    is_gga: bool,
    is_meta_gga: bool,
    hf_frac: f64,
    rsh: Option<(f64, f64, f64)>,
}

impl Drop for LibxcFunctional {
    fn drop(&mut self) {
        if let Ok(mut guard) = self.terms.lock() {
            for t in guard.iter_mut() {
                t.drop_with(self.api);
            }
        }
    }
}

impl LibxcFunctional {
    /// Load a `libxc` functional by alias (`SCAN`, `r2SCAN`, `CAM-B3LYP`, `wB97X`, `revPBE`,
    /// `M06-L`) or explicit `libxc:<name>` / `libxc:<x>+<c>` specification.
    pub fn from_spec(spec: &str) -> Result<Self> {
        let api = global_libxc().ok_or_else(|| {
            EngineError::UnsupportedFeature(
                "libxc shared library not found (optional runtime dependency, MPL-2.0, not bundled with OpenQC).\n\
                 Install via conda-forge: `conda install -c conda-forge libxc-c`\n\
                 Then set OPENQC_LIBXC_LIB to xc.dll / libxc.so. Check with: `openqc libxc-info`"
                    .into(),
            )
        })?;
        let trimmed = spec.trim();
        let owned_terms: Vec<(String, f64)> = if let Some(rest) = trimmed
            .strip_prefix("libxc:")
            .or_else(|| trimmed.strip_prefix("LIBXC:"))
        {
            rest.split('+')
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(|s| (s.to_string(), 1.0))
                .collect()
        } else if let Some(alias_terms) = resolve_libxc_terms(trimmed) {
            alias_terms
                .into_iter()
                .map(|(n, w)| (n.to_string(), w))
                .collect()
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "unknown libxc functional specification '{spec}' (use libxc:<name> or a known alias)"
            )));
        };
        Self::from_weighted_names(api, trimmed, &owned_terms)
    }

    /// Construct from explicit `(libxc_name, weight)` pairs (used for built-in cross-checks).
    pub fn from_weighted_names_global(
        display_name: &str,
        weighted: &[(String, f64)],
    ) -> Result<Self> {
        let api = global_libxc().ok_or_else(|| {
            EngineError::UnsupportedFeature("libxc shared library not found".into())
        })?;
        Self::from_weighted_names(api, display_name, weighted)
    }

    fn from_weighted_names(
        api: &'static LibxcApi,
        display_name: &str,
        weighted: &[(String, f64)],
    ) -> Result<Self> {
        if weighted.is_empty() {
            return Err(EngineError::UnsupportedFeature(format!(
                "empty libxc functional specification '{display_name}'"
            )));
        }
        let mut terms = Vec::with_capacity(weighted.len());
        let mut is_gga = false;
        let mut is_meta_gga = false;
        let mut hf_frac = 0.0_f64;
        let mut rsh: Option<(f64, f64, f64)> = None;

        for (name, weight) in weighted {
            let c_name = CString::new(name.as_str()).map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid libxc functional name '{name}'"))
            })?;
            // SAFETY: `c_name` is a valid NUL-terminated C string.
            let id = unsafe { (api.get_number)(c_name.as_ptr()) };
            if id < 0 {
                return Err(EngineError::UnsupportedFeature(format!(
                    "libxc {} does not know functional '{name}'",
                    api.version
                )));
            }
            // SAFETY: Allocate and initialize handle with `XC_POLARIZED`.
            let handle = unsafe { (api.func_alloc)() };
            if handle.is_null() {
                return Err(EngineError::Numerical("xc_func_alloc returned null".into()));
            }
            let rc = unsafe { (api.func_init)(handle, id, XC_POLARIZED) };
            if rc != 0 {
                unsafe { (api.func_free)(handle) };
                return Err(EngineError::UnsupportedFeature(format!(
                    "xc_func_init failed for '{name}' (id={id}, rc={rc})"
                )));
            }
            // Match OpenQC's density threshold carefully; keep libxc default unless tighter needed.
            let (family, flags, exx, omega, alpha, beta) = unsafe {
                let info = (api.func_get_info)(handle);
                let fam = (api.info_get_family)(info);
                let flg = (api.info_get_flags)(info);
                let ex = (api.hyb_exx_coef)(handle);
                let mut om = 0.0_f64;
                let mut al = 0.0_f64;
                let mut be = 0.0_f64;
                (api.hyb_cam_coef)(handle, &mut om, &mut al, &mut be);
                (api.set_dens_threshold)(handle, 1.0e-18);
                (fam, flg, ex, om, al, be)
            };
            if (flags & XC_FLAGS_NEEDS_LAPLACIAN) != 0 {
                let mut t = LibxcTerm {
                    handle,
                    family,
                    weight: *weight,
                };
                t.drop_with(api);
                return Err(EngineError::UnsupportedFeature(format!(
                    "libxc functional '{name}' requires the density Laplacian (not supported)"
                )));
            }
            if (flags & XC_FLAGS_VV10) != 0 {
                let mut t = LibxcTerm {
                    handle,
                    family,
                    weight: *weight,
                };
                t.drop_with(api);
                return Err(EngineError::UnsupportedFeature(format!(
                    "libxc functional '{name}' includes VV10 non-local correlation (not supported)"
                )));
            }
            match family {
                XC_FAMILY_LDA | XC_FAMILY_HYB_LDA => {}
                XC_FAMILY_GGA | XC_FAMILY_HYB_GGA => is_gga = true,
                XC_FAMILY_MGGA | XC_FAMILY_HYB_MGGA => {
                    is_gga = true;
                    is_meta_gga = true;
                }
                other => {
                    let mut t = LibxcTerm {
                        handle,
                        family,
                        weight: *weight,
                    };
                    t.drop_with(api);
                    return Err(EngineError::UnsupportedFeature(format!(
                        "unsupported libxc family {other} for '{name}'"
                    )));
                }
            }
            if (flags & XC_FLAGS_HYB_CAM) != 0 || omega > 0.0 {
                // Per libxc xc.h: alpha = LR HF fraction, alpha + beta = SR HF fraction.
                let cx_sr = weight * (alpha + beta);
                let cx_lr = weight * alpha;
                rsh = Some((omega, cx_sr, cx_lr));
                hf_frac += cx_sr;
            } else if exx != 0.0 {
                hf_frac += weight * exx;
            }
            terms.push(LibxcTerm {
                handle,
                family,
                weight: *weight,
            });
        }

        Ok(Self {
            api,
            display_name: display_name.to_string(),
            terms: Mutex::new(terms),
            is_gga,
            is_meta_gga,
            hf_frac,
            rsh,
        })
    }

    #[must_use]
    pub fn version(&self) -> &str {
        &self.api.version
    }

    /// Evaluate a single spin-polarized point via `libxc` (`rho` = alpha, beta; `gamma` = aa, ab, bb;
    /// `tau` = alpha, beta). Returns volume energy density `e_xc = rho_tot * zk` and first derivs.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_point(
        &self,
        rho_a: f64,
        rho_b: f64,
        gamma_aa: f64,
        gamma_ab: f64,
        gamma_bb: f64,
        tau_a: f64,
        tau_b: f64,
    ) -> XcPointOutput {
        let rho_tot = rho_a.max(0.0) + rho_b.max(0.0);
        if rho_tot <= 1.0e-18 {
            return XcPointOutput::default();
        }
        let rho = [rho_a.max(0.0), rho_b.max(0.0)];
        let sigma = [gamma_aa.max(0.0), gamma_ab, gamma_bb.max(0.0)];
        let lapl = [0.0_f64, 0.0_f64];
        let tau = [tau_a.max(0.0), tau_b.max(0.0)];
        let mut out = XcPointOutput::default();

        let Ok(guard) = self.terms.lock() else {
            return out;
        };
        for term in guard.iter() {
            let mut zk = [0.0_f64; 1];
            let mut vrho = [0.0_f64; 2];
            let mut vsigma = [0.0_f64; 3];
            let mut vlapl = [0.0_f64; 2];
            let mut vtau = [0.0_f64; 2];
            // SAFETY: Array lengths match `XC_POLARIZED` dimensions documented in `xc.h`.
            unsafe {
                match term.family {
                    XC_FAMILY_LDA | XC_FAMILY_HYB_LDA => {
                        (self.api.lda_exc_vxc)(
                            term.handle,
                            1,
                            rho.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                        );
                    }
                    XC_FAMILY_GGA | XC_FAMILY_HYB_GGA => {
                        (self.api.gga_exc_vxc)(
                            term.handle,
                            1,
                            rho.as_ptr(),
                            sigma.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                            vsigma.as_mut_ptr(),
                        );
                    }
                    XC_FAMILY_MGGA | XC_FAMILY_HYB_MGGA => {
                        (self.api.mgga_exc_vxc)(
                            term.handle,
                            1,
                            rho.as_ptr(),
                            sigma.as_ptr(),
                            lapl.as_ptr(),
                            tau.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                            vsigma.as_mut_ptr(),
                            vlapl.as_mut_ptr(),
                            vtau.as_mut_ptr(),
                        );
                    }
                    _ => {}
                }
            }
            let w = term.weight;
            out.e_xc += w * rho_tot * zk[0];
            out.v_rho_alpha += w * vrho[0];
            out.v_rho_beta += w * vrho[1];
            out.v_gamma_aa += w * vsigma[0];
            out.v_gamma_ab += w * vsigma[1];
            out.v_gamma_bb += w * vsigma[2];
            out.v_tau_alpha += w * vtau[0];
            out.v_tau_beta += w * vtau[1];
        }
        out
    }
}

impl XcFunctionalSpec for LibxcFunctional {
    fn name(&self) -> &str {
        &self.display_name
    }
    fn hf_exchange_fraction(&self) -> f64 {
        self.hf_frac
    }
    fn rsh_params(&self) -> Option<(f64, f64, f64)> {
        self.rsh
    }
    fn is_gga(&self) -> bool {
        self.is_gga
    }
    fn is_meta_gga(&self) -> bool {
        self.is_meta_gga
    }
    fn evaluate_point_meta(
        &self,
        rho_a: f64,
        rho_b: f64,
        gamma_aa: f64,
        gamma_ab: f64,
        gamma_bb: f64,
        tau_a: f64,
        tau_b: f64,
    ) -> XcPointOutput {
        self.evaluate_point(rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b)
    }

    fn evaluate_batch(
        &self,
        rho_a: &[f64],
        rho_b: &[f64],
        gamma_aa: &[f64],
        gamma_ab: &[f64],
        gamma_bb: &[f64],
        tau_a: &[f64],
        tau_b: &[f64],
        out: &mut [XcPointOutput],
    ) {
        let np = out.len();
        if np == 0 {
            return;
        }
        let mut rho = vec![0.0_f64; 2 * np];
        let mut sigma = vec![0.0_f64; 3 * np];
        let lapl = vec![0.0_f64; 2 * np];
        let mut tau = vec![0.0_f64; 2 * np];
        let mut rho_tot = vec![0.0_f64; np];
        for g in 0..np {
            let ra = rho_a[g].max(0.0);
            let rb = rho_b[g].max(0.0);
            rho[2 * g] = ra;
            rho[2 * g + 1] = rb;
            rho_tot[g] = ra + rb;
            sigma[3 * g] = gamma_aa[g].max(0.0);
            sigma[3 * g + 1] = gamma_ab[g];
            sigma[3 * g + 2] = gamma_bb[g].max(0.0);
            tau[2 * g] = tau_a[g].max(0.0);
            tau[2 * g + 1] = tau_b[g].max(0.0);
            out[g] = XcPointOutput::default();
        }
        let mut zk = vec![0.0_f64; np];
        let mut vrho = vec![0.0_f64; 2 * np];
        let mut vsigma = vec![0.0_f64; 3 * np];
        let mut vlapl = vec![0.0_f64; 2 * np];
        let mut vtau = vec![0.0_f64; 2 * np];
        let Ok(guard) = self.terms.lock() else {
            return;
        };
        for term in guard.iter() {
            // SAFETY: Array lengths match `XC_POLARIZED` dimensions documented in `xc.h` for `np` points.
            unsafe {
                match term.family {
                    XC_FAMILY_LDA | XC_FAMILY_HYB_LDA => {
                        (self.api.lda_exc_vxc)(
                            term.handle,
                            np,
                            rho.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                        );
                    }
                    XC_FAMILY_GGA | XC_FAMILY_HYB_GGA => {
                        (self.api.gga_exc_vxc)(
                            term.handle,
                            np,
                            rho.as_ptr(),
                            sigma.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                            vsigma.as_mut_ptr(),
                        );
                    }
                    XC_FAMILY_MGGA | XC_FAMILY_HYB_MGGA => {
                        (self.api.mgga_exc_vxc)(
                            term.handle,
                            np,
                            rho.as_ptr(),
                            sigma.as_ptr(),
                            lapl.as_ptr(),
                            tau.as_ptr(),
                            zk.as_mut_ptr(),
                            vrho.as_mut_ptr(),
                            vsigma.as_mut_ptr(),
                            vlapl.as_mut_ptr(),
                            vtau.as_mut_ptr(),
                        );
                    }
                    _ => {}
                }
            }
            let w = term.weight;
            let is_gga_t = matches!(
                term.family,
                XC_FAMILY_GGA | XC_FAMILY_HYB_GGA | XC_FAMILY_MGGA | XC_FAMILY_HYB_MGGA
            );
            let is_mgga_t = matches!(term.family, XC_FAMILY_MGGA | XC_FAMILY_HYB_MGGA);
            for g in 0..np {
                if rho_tot[g] <= 1.0e-18 {
                    continue;
                }
                let o = &mut out[g];
                o.e_xc += w * rho_tot[g] * zk[g];
                o.v_rho_alpha += w * vrho[2 * g];
                o.v_rho_beta += w * vrho[2 * g + 1];
                if is_gga_t {
                    o.v_gamma_aa += w * vsigma[3 * g];
                    o.v_gamma_ab += w * vsigma[3 * g + 1];
                    o.v_gamma_bb += w * vsigma[3 * g + 2];
                }
                if is_mgga_t {
                    o.v_tau_alpha += w * vtau[2 * g];
                    o.v_tau_beta += w * vtau[2 * g + 1];
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::xc::{XcFunctional, evaluate_xc_point_meta};

    #[test]
    fn live_libxc_crosschecks_builtins_and_aliases() {
        let Some(info) = probe_libxc() else {
            eprintln!("skipping live libxc test: library not found");
            return;
        };
        eprintln!(
            "loaded libxc {} ({} functionals) from {}",
            info.version, info.n_functionals, info.path
        );

        let pairs: &[(XcFunctional, &[(&str, f64)])] = &[
            (XcFunctional::Pbe, &[("gga_x_pbe", 1.0), ("gga_c_pbe", 1.0)]),
            (
                XcFunctional::Blyp,
                &[("gga_x_b88", 1.0), ("gga_c_lyp", 1.0)],
            ),
            (XcFunctional::B3lyp, &[("hyb_gga_xc_b3lyp", 1.0)]),
            (XcFunctional::Pbe0, &[("hyb_gga_xc_pbeh", 1.0)]),
            (
                XcFunctional::Tpss,
                &[("mgga_x_tpss", 1.0), ("mgga_c_tpss", 1.0)],
            ),
            (
                XcFunctional::M062x,
                &[("hyb_mgga_x_m06_2x", 1.0), ("mgga_c_m06_2x", 1.0)],
            ),
            (XcFunctional::Wb97xd, &[("hyb_gga_xc_wb97x_d", 1.0)]),
        ];

        // Representative valence/core spin-polarized point
        let (ra, rb, gaa, gab, gbb, ta, tb) = (0.12, 0.08, 0.04, 0.025, 0.02, 0.18, 0.11);
        for &(builtin, libxc_terms) in pairs {
            let owned: Vec<(String, f64)> = libxc_terms
                .iter()
                .map(|&(n, w)| (n.to_string(), w))
                .collect();
            let lx = LibxcFunctional::from_weighted_names_global(builtin.name(), &owned)
                .unwrap_or_else(|e| panic!("init {} failed: {e}", builtin.name()));
            let a = evaluate_xc_point_meta(builtin, ra, rb, gaa, gab, gbb, ta, tb);
            let b = lx.evaluate_point(ra, rb, gaa, gab, gbb, ta, tb);
            let de = (a.e_xc - b.e_xc).abs();
            let dvr = (a.v_rho_alpha - b.v_rho_alpha).abs();
            let dvg = (a.v_gamma_aa - b.v_gamma_aa).abs();
            let dvt = (a.v_tau_alpha - b.v_tau_alpha).abs();
            eprintln!(
                "  {:8}: |de|={de:.3e} |dvr|={dvr:.3e} |dvg|={dvg:.3e} |dvt|={dvt:.3e} hf={:.4} rsh={:?}",
                builtin.name(),
                lx.hf_exchange_fraction(),
                lx.rsh_params()
            );
            // Note: TPSS uses rounded mu=0.21951 (diff ~1e-6); others match to ~1e-10!
            let tol = if matches!(builtin, XcFunctional::Tpss) {
                1.0e-5
            } else {
                1.0e-8
            };
            assert!(
                de < tol,
                "{} e_xc mismatch vs libxc: {de:.3e} (builtin={}, libxc={})",
                builtin.name(),
                a.e_xc,
                b.e_xc
            );
        }

        // Verify all 6 requested aliases initialize and evaluate cleanly
        for &(alias, _) in LIBXC_ALIASES {
            let f = LibxcFunctional::from_spec(alias)
                .unwrap_or_else(|e| panic!("alias {alias} failed: {e}"));
            let out = f.evaluate_point(ra, rb, gaa, gab, gbb, ta, tb);
            assert!(
                out.e_xc.is_finite(),
                "alias {alias} returned non-finite e_xc"
            );
            eprintln!(
                "  alias {:10}: e_xc={:.8} hf={:.4} rsh={:?}",
                alias,
                out.e_xc,
                f.hf_exchange_fraction(),
                f.rsh_params()
            );
        }
    }
}
