//! Minimal cross-platform runtime shared-library loader for optional `libxc`
//! (MPL-2.0, loaded dynamically at runtime via `OPENQC_LIBXC_LIB`, never bundled or linked).

use std::os::raw::c_void;

#[cfg(windows)]
const LOAD_LIBRARY_SEARCH_DEFAULT_DIRS: u32 = 0x0000_1000;
#[cfg(windows)]
const LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR: u32 = 0x0000_0100;

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryExW(
        lp_lib_file_name: *const u16,
        h_file: *mut c_void,
        dw_flags: u32,
    ) -> *mut c_void;
    fn AddDllDirectory(new_directory: *const u16) -> *mut c_void;
    fn SetDefaultDllDirectories(directory_flags: u32) -> i32;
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

// SAFETY: OS shared-library handles and resolved C function pointers stay valid until process exit.
unsafe impl Send for DynamicLib {}
unsafe impl Sync for DynamicLib {}

impl DynamicLib {
    pub(crate) fn open(candidate: &str) -> Option<Self> {
        #[cfg(windows)]
        let handle = {
            use std::os::windows::ffi::OsStrExt;
            let path = std::path::Path::new(candidate);
            let wide: Vec<u16> = path
                .as_os_str()
                .encode_wide()
                .chain(std::iter::once(0))
                .collect();
            let flags = if path.is_absolute() {
                if let Some(dir) = path.parent() {
                    let dir_wide: Vec<u16> = dir
                        .as_os_str()
                        .encode_wide()
                        .chain(std::iter::once(0))
                        .collect();
                    // SAFETY: Registers the DLL directory so sibling/plugin DLLs resolve cleanly
                    // without modifying PATH.
                    unsafe {
                        let _ = SetDefaultDllDirectories(LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
                        let _ = AddDllDirectory(dir_wide.as_ptr());
                    }
                }
                LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_DEFAULT_DIRS
            } else {
                0
            };
            // SAFETY: `wide` is NUL-terminated UTF-16; `h_file` is null per Win32 spec.
            unsafe { LoadLibraryExW(wide.as_ptr(), std::ptr::null_mut(), flags) }
        };
        #[cfg(unix)]
        let handle = {
            let c_name = std::ffi::CString::new(candidate).ok()?;
            // SAFETY: `c_name` is NUL-terminated; `RTLD_LAZY` = 1.
            unsafe { dlopen(c_name.as_ptr(), 1) }
        };
        if handle.is_null() {
            None
        } else {
            Some(Self { handle })
        }
    }

    /// Resolve a C symbol by name.
    ///
    /// # Safety
    /// Caller must ensure `T` matches the exact C ABI signature of `name` in `xc.h`.
    pub(crate) unsafe fn symbol<T: Copy>(&self, name: &str) -> Option<T> {
        debug_assert_eq!(std::mem::size_of::<T>(), std::mem::size_of::<*mut c_void>());
        let c_name = std::ffi::CString::new(name).ok()?;
        #[cfg(windows)]
        // SAFETY: `self.handle` is valid and `c_name` is NUL-terminated.
        let ptr = unsafe { GetProcAddress(self.handle, c_name.as_ptr()) };
        #[cfg(unix)]
        // SAFETY: `self.handle` is valid and `c_name` is NUL-terminated.
        let ptr = unsafe { dlsym(self.handle, c_name.as_ptr()) };
        if ptr.is_null() {
            None
        } else {
            // SAFETY: Caller guarantees `T` matches the symbol's ABI.
            Some(unsafe { std::mem::transmute_copy(&ptr) })
        }
    }
}

impl Drop for DynamicLib {
    fn drop(&mut self) {
        // Intentionally keep the handle mapped for the process lifetime (safe across worker TLS).
        let _ = self.handle;
    }
}
