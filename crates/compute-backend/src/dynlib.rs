//! Minimal cross-platform runtime shared-library loader for GPU drivers
//! (`nvcuda.dll` / `libcuda.so.1`, `vulkan-1.dll` / `libvulkan.so.1`).

use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_void};

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryA(lp_lib_file_name: *const c_char) -> *mut c_void;
    fn GetProcAddress(h_module: *mut c_void, lp_proc_name: *const c_char) -> *mut c_void;
    fn FreeLibrary(h_lib_module: *mut c_void) -> i32;
}

#[cfg(unix)]
unsafe extern "C" {
    fn dlopen(filename: *const c_char, flags: i32) -> *mut c_void;
    fn dlsym(handle: *mut c_void, symbol: *const c_char) -> *mut c_void;
    fn dlclose(handle: *mut c_void) -> i32;
}

/// Dynamically loaded shared library handle, closed on drop.
pub(crate) struct DynamicLib {
    handle: *mut c_void,
}

// Library handles and driver symbol tables are process-wide thread-safe.
unsafe impl Send for DynamicLib {}
unsafe impl Sync for DynamicLib {}

impl DynamicLib {
    pub(crate) fn open_any(candidates: &[&str]) -> Option<Self> {
        for &name in candidates {
            let Ok(c_name) = CString::new(name) else {
                continue;
            };
            #[cfg(windows)]
            let handle = unsafe { LoadLibraryA(c_name.as_ptr()) };
            #[cfg(unix)]
            let handle = unsafe {
                dlopen(c_name.as_ptr(), 1 /* RTLD_LAZY */)
            };

            if !handle.is_null() {
                return Some(Self { handle });
            }
        }
        None
    }

    pub(crate) unsafe fn symbol<T: Copy>(&self, name: &str) -> Option<T> {
        debug_assert_eq!(std::mem::size_of::<T>(), std::mem::size_of::<*mut c_void>());
        let c_name = CString::new(name).ok()?;
        #[cfg(windows)]
        let ptr = unsafe { GetProcAddress(self.handle, c_name.as_ptr()) };
        #[cfg(unix)]
        let ptr = unsafe { dlsym(self.handle, c_name.as_ptr()) };
        if ptr.is_null() {
            None
        } else {
            Some(unsafe { std::mem::transmute_copy(&ptr) })
        }
    }
}

impl Drop for DynamicLib {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            #[cfg(windows)]
            unsafe {
                let _ = FreeLibrary(self.handle);
            }
            #[cfg(unix)]
            unsafe {
                let _ = dlclose(self.handle);
            }
        }
    }
}

pub(crate) fn cstr_buf_to_string(buf: &[u8]) -> String {
    let ptr = buf.as_ptr().cast::<c_char>();
    let len = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
    if len == 0 {
        return String::new();
    }
    unsafe { CStr::from_ptr(ptr) }
        .to_string_lossy()
        .trim()
        .to_string()
}
