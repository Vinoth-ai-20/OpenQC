//! Minimal C ABI shared library (`cdylib`) for OpenQC.
//!
//! Exports four functions for `ctypes` / C / C++ callers (no PyO3 dependency):
//! - `openqc_version() -> *mut c_char`
//! - `openqc_capabilities() -> *mut c_char`
//! - `openqc_run_json(input_json: *const c_char) -> *mut c_char`
//! - `openqc_free_string(ptr: *mut c_char)`
//!
//! Every non-null returned pointer is allocated with [`CString::into_raw`] and MUST be
//! freed by calling [`openqc_free_string`] exactly once.

use std::ffi::{CStr, CString, c_char};

use compute_backend::CpuReferenceBackend;
use serde_json::{Value, json};

fn to_c_ptr(s: String) -> *mut c_char {
    CString::new(s)
        .unwrap_or_else(|_| CString::new("{\"success\":false,\"error\":{\"error_type\":\"ffi_nul\",\"error_message\":\"interior NUL in output\"}}").expect("static cstr"))
        .into_raw()
}

/// Return the OpenQC semantic version string as a heap-allocated NUL-terminated UTF-8 C string.
#[unsafe(no_mangle)]
pub extern "C" fn openqc_version() -> *mut c_char {
    to_c_ptr(env!("CARGO_PKG_VERSION").to_string())
}

/// Return a JSON capabilities summary as a heap-allocated NUL-terminated UTF-8 C string.
#[unsafe(no_mangle)]
pub extern "C" fn openqc_capabilities() -> *mut c_char {
    let caps = json!({
        "engine": "OpenQC",
        "version": env!("CARGO_PKG_VERSION"),
        "schema_versions": {
            "capabilities_schema": 1,
            "results_schema": 2,
            "results_schema_supported": [1, 2],
        },
        "drivers": ["energy", "gradient", "hessian", "properties"],
        "api": "openqc-capi",
    });
    to_c_ptr(caps.to_string())
}

/// Execute a QCSchema v1 `AtomicInput` JSON request and return a QCSchema v1 `AtomicResult` JSON
/// string (always encoding errors with `success: false` and `error`).
///
/// # Safety
/// `input_json` must either be null or point to a valid NUL-terminated UTF-8 C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn openqc_run_json(input_json: *const c_char) -> *mut c_char {
    if input_json.is_null() {
        return to_c_ptr(
            json!({
                "schema_name": "qcschema_output",
                "schema_version": 1,
                "success": false,
                "return_result": null,
                "properties": {},
                "error": { "error_type": "null_input", "error_message": "input_json pointer was null" }
            })
            .to_string(),
        );
    }
    // SAFETY: Caller guarantees `input_json` points to a valid NUL-terminated C string.
    let raw = match unsafe { CStr::from_ptr(input_json) }.to_str() {
        Ok(s) => s,
        Err(e) => {
            return to_c_ptr(
                json!({
                    "schema_name": "qcschema_output",
                    "schema_version": 1,
                    "success": false,
                    "return_result": null,
                    "properties": {},
                    "error": { "error_type": "invalid_utf8", "error_message": e.to_string() }
                })
                .to_string(),
            );
        }
    };
    let parsed: Value = match serde_json::from_str(raw) {
        Ok(v) => v,
        Err(e) => {
            return to_c_ptr(
                json!({
                    "schema_name": "qcschema_output",
                    "schema_version": 1,
                    "success": false,
                    "return_result": null,
                    "properties": {},
                    "error": { "error_type": "invalid_json", "error_message": e.to_string() }
                })
                .to_string(),
            );
        }
    };
    let backend = CpuReferenceBackend::detect();
    let result = job_runner::qcschema::execute_qcschema_input(&parsed, &backend);
    to_c_ptr(result.to_string())
}

/// Free a C string previously returned by `openqc_version`, `openqc_capabilities`, or `openqc_run_json`.
///
/// # Safety
/// `ptr` must either be null or a pointer returned by one of the `openqc_*` functions above
/// that has not yet been freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn openqc_free_string(ptr: *mut c_char) {
    if !ptr.is_null() {
        // SAFETY: Pointer originated from `CString::into_raw` in this library.
        unsafe {
            let _ = CString::from_raw(ptr);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn take_string(ptr: *mut c_char) -> String {
        assert!(!ptr.is_null());
        // SAFETY: `ptr` was just returned by one of our `openqc_*` exports.
        let s = unsafe { CStr::from_ptr(ptr) }
            .to_str()
            .expect("utf8")
            .to_string();
        unsafe { openqc_free_string(ptr) };
        s
    }

    #[test]
    fn capi_version_capabilities_and_qcschema_roundtrip() {
        assert_eq!(take_string(openqc_version()), env!("CARGO_PKG_VERSION"));
        let caps: Value =
            serde_json::from_str(&take_string(openqc_capabilities())).expect("caps json");
        assert_eq!(caps["engine"], "OpenQC");
        assert_eq!(caps["schema_versions"]["results_schema"], 2);

        let inp = CString::new(
            json!({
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
            })
            .to_string(),
        )
        .unwrap();
        // SAFETY: `inp` is a valid NUL-terminated UTF-8 CString.
        let out_txt = take_string(unsafe { openqc_run_json(inp.as_ptr()) });
        let out: Value = serde_json::from_str(&out_txt).expect("out json");
        assert_eq!(out["success"], true);
        let e = out["return_result"].as_f64().expect("energy");
        assert!((e - (-1.116_759)).abs() < 1.0e-3);

        // SAFETY: null pointer is explicitly handled.
        let null_out: Value =
            serde_json::from_str(&take_string(unsafe { openqc_run_json(std::ptr::null()) }))
                .expect("null json");
        assert_eq!(null_out["success"], false);
    }
}
