//! Minimal cross-platform runtime shared-library loader for optional `s-dftd3`
//! (LGPL-3.0-or-later, loaded at runtime, never distributed with OpenQC).

use std::os::raw::c_void;

#[cfg(windows)]
const LOAD_WITH_ALTERED_SEARCH_PATH: u32 = 0x0000_0008;

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryExW(
        lp_lib_file_name: *const u16,
        h_file: *mut c_void,
        dw_flags: u32,
    ) -> *mut c_void;
    fn GetProcAddress(
        h_module: *mut c_void,
        lp_proc_name: *const std::os::raw::c_char,
    ) -> *mut c_void;
}

#[cfg(windows)]
fn load_flags_for_candidate(candidate: &str) -> u32 {
    if std::path::Path::new(candidate).is_absolute() {
        LOAD_WITH_ALTERED_SEARCH_PATH
    } else {
        0
    }
}

#[cfg(unix)]
unsafe extern "C" {
    fn dlopen(filename: *const std::os::raw::c_char, flags: i32) -> *mut c_void;
    fn dlsym(handle: *mut c_void, symbol: *const std::os::raw::c_char) -> *mut c_void;
}

pub(crate) struct DynamicLib {
    handle: *mut c_void,
}

// SAFETY: OS shared-library handles and resolved C function pointers remain valid until process
// exit and are only invoked behind a `Mutex` in `SDftd3Backend`.
unsafe impl Send for DynamicLib {}
unsafe impl Sync for DynamicLib {}

impl DynamicLib {
    pub(crate) fn open(candidate: &str) -> Option<Self> {
        #[cfg(windows)]
        let handle = {
            use std::os::windows::ffi::OsStrExt;
            let wide: Vec<u16> = std::ffi::OsStr::new(candidate)
                .encode_wide()
                .chain(std::iter::once(0))
                .collect();
            let flags = load_flags_for_candidate(candidate);
            // SAFETY: `wide` is a valid NUL-terminated UTF-16 string; `h_file` is null as required
            // by Win32; `LOAD_WITH_ALTERED_SEARCH_PATH` is used only for absolute DLL paths so
            // sibling runtime DLLs (libgfortran, libgomp, libgcc, libmctc-lib) resolve from the
            // DLL's own directory without modifying PATH.
            unsafe { LoadLibraryExW(wide.as_ptr(), std::ptr::null_mut(), flags) }
        };
        #[cfg(unix)]
        let handle = {
            let c_name = std::ffi::CString::new(candidate).ok()?;
            // SAFETY: `c_name` is a valid NUL-terminated string; `RTLD_LAZY` = 1.
            unsafe { dlopen(c_name.as_ptr(), 1) }
        };
        if handle.is_null() {
            None
        } else {
            Some(Self { handle })
        }
    }

    /// Resolve a C function pointer symbol by name.
    ///
    /// # Safety
    /// Caller must ensure `T` matches the exact C ABI signature of `name` in `s-dftd3.h`.
    pub(crate) unsafe fn symbol<T: Copy>(&self, name: &str) -> Option<T> {
        debug_assert_eq!(std::mem::size_of::<T>(), std::mem::size_of::<*mut c_void>());
        let c_name = std::ffi::CString::new(name).ok()?;
        #[cfg(windows)]
        // SAFETY: `self.handle` is a valid loaded module handle and `c_name` is NUL-terminated.
        let ptr = unsafe { GetProcAddress(self.handle, c_name.as_ptr()) };
        #[cfg(unix)]
        // SAFETY: `self.handle` is a valid `dlopen` handle and `c_name` is NUL-terminated.
        let ptr = unsafe { dlsym(self.handle, c_name.as_ptr()) };
        if ptr.is_null() {
            None
        } else {
            // SAFETY: Caller guarantees `T` is a function pointer matching the symbol's ABI.
            Some(unsafe { std::mem::transmute_copy(&ptr) })
        }
    }
}

impl Drop for DynamicLib {
    fn drop(&mut self) {
        // Intentionally do not call `dlclose`/`FreeLibrary`: `s-dftd3` is a Fortran/OpenMP
        // (`libgomp`) shared library; unloading it with `dlclose` causes SIGSEGV during
        // OpenMP TLS/worker teardown on Linux. Keeping the handle mapped for the process
        // lifetime is safe and avoids repeated library reloads.
        let _ = self.handle;
    }
}

#[cfg(all(test, windows))]
mod tests {
    use super::*;

    #[test]
    fn windows_altered_search_path_only_for_absolute_paths() {
        assert_eq!(
            load_flags_for_candidate(
                r"D:\Tools\miniforge3\envs\openqc-dftd3\Library\bin\libs-dftd3-1.dll"
            ),
            LOAD_WITH_ALTERED_SEARCH_PATH
        );
        assert_eq!(load_flags_for_candidate("libs-dftd3-1.dll"), 0);
    }
}
