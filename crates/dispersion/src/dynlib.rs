//! Minimal cross-platform runtime shared-library loader for optional `s-dftd3`
//! (LGPL-3.0-or-later, loaded at runtime, never distributed with OpenQC).

use std::ffi::CString;
use std::os::raw::c_void;

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryA(lp_lib_file_name: *const std::os::raw::c_char) -> *mut c_void;
    fn GetProcAddress(
        h_module: *mut c_void,
        lp_proc_name: *const std::os::raw::c_char,
    ) -> *mut c_void;
}

#[cfg(unix)]
unsafe extern "C" {
    fn dlopen(filename: *const std::os::raw::c_char, flags: i32) -> *mut c_void;
    fn dlsym(handle: *mut c_void, symbol: *const std::os::raw::c_char) -> *mut c_void;
}

pub(crate) struct DynamicLib {
    handle: *mut c_void,
}

// SAFETY: OS shared-library handles and resolved C function pointers remain valid until `dlclose`/`FreeLibrary`
// on Drop and are only invoked behind a `Mutex` in `SDftd3Backend`.
unsafe impl Send for DynamicLib {}
unsafe impl Sync for DynamicLib {}

impl DynamicLib {
    pub(crate) fn open(candidate: &str) -> Option<Self> {
        let c_name = CString::new(candidate).ok()?;
        #[cfg(windows)]
        // SAFETY: `c_name` is a valid NUL-terminated string.
        let handle = unsafe { LoadLibraryA(c_name.as_ptr()) };
        #[cfg(unix)]
        // SAFETY: `c_name` is a valid NUL-terminated string; `RTLD_LAZY` = 1.
        let handle = unsafe { dlopen(c_name.as_ptr(), 1) };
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
        let c_name = CString::new(name).ok()?;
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
