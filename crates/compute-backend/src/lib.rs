//! Capability-based compute backend discovery and CPU FP64 reference interface.

pub mod cuda;
mod dynlib;
pub mod vulkan;

use linear_algebra::{Matrix64, SymmetricEigen};
use quantum_types::Result;
use serde::{Deserialize, Serialize};

pub use cuda::{CudaComputeBackend, CudaDeviceInfo, probe_cuda_devices};
pub use vulkan::{VulkanDeviceInfo, probe_vulkan_devices};

/// Supported execution backend families.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BackendKind {
    CpuReference,
    Cuda,
    Hip,
    Vulkan,
    Metal,
}

/// Runtime hardware capabilities used for precision-aware dispatch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeviceCapabilities {
    pub backend: BackendKind,
    pub device_name: String,
    pub supports_fp64: bool,
    pub logical_threads: usize,
    pub vram_bytes: Option<u64>,
}

/// Telemetry snapshot reported by live GPU compute backends.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct GpuTelemetry {
    pub device_name: String,
    pub kernel_launches: u64,
    pub dgemm_calls: u64,
    pub bytes_htod: u64,
    pub bytes_dtoh: u64,
    pub gpu_compute_ms: f64,
}

/// Abstract compute operations shared between CPU reference and GPU backends.
pub trait ComputeBackend: Send + Sync {
    fn capabilities(&self) -> &DeviceCapabilities;

    /// Matrix multiplication $C = A B$ in IEEE-754 FP64.
    fn matmul(&self, a: &Matrix64, b: &Matrix64) -> Result<Matrix64>;

    /// Matrix multiplication $C = A^T B$ in IEEE-754 FP64 (`A` is `K x M`, `B` is `K x N`, `C` is `M x N`).
    fn matmul_at_b(&self, a: &Matrix64, b: &Matrix64) -> Result<Matrix64> {
        let a_t = a.transpose();
        self.matmul(&a_t, b)
    }

    /// Per-row inner product $y_r = \sum_c A_{r,c} B_{r,c}$ for same-shaped matrices.
    fn row_dot(&self, a: &Matrix64, b: &Matrix64) -> Result<Vec<f64>> {
        let (rows, cols) = (a.nrows(), a.ncols());
        let mut out = vec![0.0_f64; rows];
        for (r, slot) in out.iter_mut().enumerate() {
            let mut acc = 0.0;
            for c in 0..cols {
                acc += a.get(r, c) * b.get(r, c);
            }
            *slot = acc;
        }
        Ok(out)
    }

    /// Symmetric eigendecomposition $A V = V \operatorname{diag}(\lambda)$.
    fn symmetric_eigh(&self, a: &Matrix64) -> Result<SymmetricEigen>;

    /// Optional live GPU kernel telemetry.
    fn gpu_telemetry(&self) -> Option<GpuTelemetry> {
        None
    }
}

/// Authoritative CPU IEEE-754 FP64 reference backend powered by `rayon` and `faer`.
#[derive(Debug, Clone)]
pub struct CpuReferenceBackend {
    caps: DeviceCapabilities,
}

impl CpuReferenceBackend {
    /// Probe the local CPU runtime and initialize the reference backend.
    #[must_use]
    pub fn detect() -> Self {
        let logical_threads = rayon::current_num_threads();
        tracing::debug!(
            backend = "CpuReference",
            arch = std::env::consts::ARCH,
            logical_threads,
            "Initialized CPU FP64 reference compute backend"
        );
        Self {
            caps: DeviceCapabilities {
                backend: BackendKind::CpuReference,
                device_name: std::env::consts::ARCH.to_string(),
                supports_fp64: true,
                logical_threads,
                vram_bytes: None,
            },
        }
    }
}

impl Default for CpuReferenceBackend {
    fn default() -> Self {
        Self::detect()
    }
}

impl ComputeBackend for CpuReferenceBackend {
    fn capabilities(&self) -> &DeviceCapabilities {
        &self.caps
    }

    fn matmul(&self, a: &Matrix64, b: &Matrix64) -> Result<Matrix64> {
        a.matmul(b)
    }

    fn symmetric_eigh(&self, a: &Matrix64) -> Result<SymmetricEigen> {
        a.symmetric_eigh()
    }
}

/// Runtime backend selection policy (`Auto`, `Cpu`, `Cuda`, `CudaRequired`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum BackendRequest {
    #[default]
    Auto,
    Cpu,
    Cuda,
    /// Strict mandatory GPU mode: fails fast unless a live FP64-capable CUDA device initializes.
    CudaRequired,
}

/// Initialize the mandatory FP64 GPU backend on `ordinal`, failing loudly if unavailable.
pub fn require_gpu_backend(ordinal: i32) -> Result<Box<dyn ComputeBackend>> {
    Ok(Box::new(CudaComputeBackend::new(ordinal)?))
}

/// Enumerate all discovered CPU, CUDA, and Vulkan capabilities on the host.
#[must_use]
pub fn discover_all_capabilities() -> Vec<DeviceCapabilities> {
    let mut list = vec![CpuReferenceBackend::detect().capabilities().clone()];
    for c in probe_cuda_devices() {
        list.push(DeviceCapabilities {
            backend: BackendKind::Cuda,
            device_name: format!(
                "{} (sm_{}{}, {} SMs)",
                c.name, c.cc_major, c.cc_minor, c.sm_count
            ),
            supports_fp64: c.cc_major >= 6,
            logical_threads: list[0].logical_threads,
            vram_bytes: Some(c.vram_bytes),
        });
    }
    for v in probe_vulkan_devices() {
        list.push(DeviceCapabilities {
            backend: BackendKind::Vulkan,
            device_name: format!(
                "{} ({}, Vulkan {})",
                v.device_name, v.device_type, v.api_version
            ),
            supports_fp64: v.supports_fp64,
            logical_threads: list[0].logical_threads,
            vram_bytes: Some(v.device_local_vram_bytes),
        });
    }
    list
}

/// Return `(total_physical_ram_mb, physical_cores)` using fast OS APIs (zero subprocesses).
/// Return current host system RAM used (MiB) via direct OS APIs without spawning subprocesses.
#[must_use]
pub fn current_system_ram_used_mb() -> Option<f64> {
    #[cfg(target_os = "windows")]
    {
        #[repr(C)]
        #[allow(non_snake_case)]
        struct MemoryStatusEx {
            dwLength: u32,
            dwMemoryLoad: u32,
            ullTotalPhys: u64,
            ullAvailPhys: u64,
            ullTotalPageFile: u64,
            ullAvailPageFile: u64,
            ullTotalVirtual: u64,
            ullAvailVirtual: u64,
            ullAvailExtendedVirtual: u64,
        }
        unsafe extern "system" {
            fn GlobalMemoryStatusEx(lp_buffer: *mut MemoryStatusEx) -> i32;
        }
        let mut ms = std::mem::MaybeUninit::<MemoryStatusEx>::zeroed();
        unsafe {
            (*ms.as_mut_ptr()).dwLength = std::mem::size_of::<MemoryStatusEx>() as u32;
            if GlobalMemoryStatusEx(ms.as_mut_ptr()) != 0 {
                let s = ms.assume_init();
                let used = s.ullTotalPhys.saturating_sub(s.ullAvailPhys);
                Some(used as f64 / (1024.0 * 1024.0))
            } else {
                None
            }
        }
    }
    #[cfg(target_os = "linux")]
    {
        let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
        let mut total_kb = None;
        let mut avail_kb = None;
        for line in meminfo.lines() {
            if let Some(rest) = line.strip_prefix("MemTotal:") {
                total_kb = rest
                    .split_whitespace()
                    .next()
                    .and_then(|s| s.parse::<f64>().ok());
            } else if let Some(rest) = line.strip_prefix("MemAvailable:") {
                avail_kb = rest
                    .split_whitespace()
                    .next()
                    .and_then(|s| s.parse::<f64>().ok());
            }
            if total_kb.is_some() && avail_kb.is_some() {
                break;
            }
        }
        match (total_kb, avail_kb) {
            (Some(t), Some(a)) => Some(((t - a) / 1024.0).max(0.0)),
            _ => None,
        }
    }
    #[cfg(not(any(target_os = "windows", target_os = "linux")))]
    {
        None
    }
}

pub fn host_ram_mb_and_physical_cores() -> (Option<f64>, Option<u32>) {
    #[cfg(target_os = "windows")]
    {
        #[repr(C)]
        #[allow(non_snake_case)]
        struct MemoryStatusEx {
            dwLength: u32,
            dwMemoryLoad: u32,
            ullTotalPhys: u64,
            ullAvailPhys: u64,
            ullTotalPageFile: u64,
            ullAvailPageFile: u64,
            ullTotalVirtual: u64,
            ullAvailVirtual: u64,
            ullAvailExtendedVirtual: u64,
        }
        unsafe extern "system" {
            fn GlobalMemoryStatusEx(lp_buffer: *mut MemoryStatusEx) -> i32;
            fn GetLogicalProcessorInformation(buffer: *mut u8, returned_length: *mut u32) -> i32;
        }
        let mut ms = std::mem::MaybeUninit::<MemoryStatusEx>::zeroed();
        let ram_mb = unsafe {
            (*ms.as_mut_ptr()).dwLength = std::mem::size_of::<MemoryStatusEx>() as u32;
            if GlobalMemoryStatusEx(ms.as_mut_ptr()) != 0 {
                Some(ms.assume_init().ullTotalPhys as f64 / (1024.0 * 1024.0))
            } else {
                None
            }
        };
        let mut len: u32 = 0;
        unsafe {
            GetLogicalProcessorInformation(std::ptr::null_mut(), &mut len);
        }
        let cores = if len > 0 {
            let mut buf = vec![0u8; len as usize];
            let ok = unsafe { GetLogicalProcessorInformation(buf.as_mut_ptr(), &mut len) };
            if ok != 0 {
                let rec_sz = if std::mem::size_of::<usize>() == 8 {
                    32
                } else {
                    24
                };
                let rel_off = if std::mem::size_of::<usize>() == 8 {
                    8
                } else {
                    4
                };
                let mut cnt = 0u32;
                for off in (0..(len as usize)).step_by(rec_sz) {
                    if off + rel_off + 4 <= buf.len() {
                        let rel = u32::from_le_bytes([
                            buf[off + rel_off],
                            buf[off + rel_off + 1],
                            buf[off + rel_off + 2],
                            buf[off + rel_off + 3],
                        ]);
                        if rel == 0 {
                            cnt += 1;
                        }
                    }
                }
                (cnt > 0).then_some(cnt)
            } else {
                None
            }
        } else {
            None
        };
        (ram_mb, cores)
    }

    #[cfg(not(target_os = "windows"))]
    {
        (None, None)
    }
}

/// Return peak resident/working-set memory in bytes for the current process using OS APIs.
pub fn current_peak_process_ram_bytes() -> Option<u64> {
    #[cfg(target_os = "windows")]
    {
        #[repr(C)]
        #[allow(non_snake_case)]
        struct ProcessMemoryCounters {
            cb: u32,
            PageFaultCount: u32,
            PeakWorkingSetSize: usize,
            WorkingSetSize: usize,
            QuotaPeakPagedPoolUsage: usize,
            QuotaPagedPoolUsage: usize,
            QuotaPeakNonPagedPoolUsage: usize,
            QuotaNonPagedPoolUsage: usize,
            PagefileUsage: usize,
            PeakPagefileUsage: usize,
        }
        unsafe extern "system" {
            fn GetCurrentProcess() -> *mut std::ffi::c_void;
            fn K32GetProcessMemoryInfo(
                process: *mut std::ffi::c_void,
                ppsmem_counters: *mut ProcessMemoryCounters,
                cb: u32,
            ) -> i32;
        }
        let mut pmc = std::mem::MaybeUninit::<ProcessMemoryCounters>::zeroed();
        let cb = std::mem::size_of::<ProcessMemoryCounters>() as u32;
        unsafe {
            (*pmc.as_mut_ptr()).cb = cb;
            if K32GetProcessMemoryInfo(GetCurrentProcess(), pmc.as_mut_ptr(), cb) != 0 {
                return Some(pmc.assume_init().PeakWorkingSetSize as u64);
            }
        }
        None
    }

    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status").ok()?;
        for key in ["VmHWM:", "VmRSS:"] {
            if let Some(line) = status.lines().find(|l| l.starts_with(key)) {
                let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
                return Some(kb * 1024);
            }
        }
        None
    }

    #[cfg(target_os = "macos")]
    {
        #[repr(C)]
        struct Timeval {
            tv_sec: i64,
            tv_usec: i32,
        }
        #[repr(C)]
        struct Rusage {
            ru_utime: Timeval,
            ru_stime: Timeval,
            ru_maxrss: i64,
            _pad: [i64; 13],
        }
        unsafe extern "C" {
            fn getrusage(who: i32, usage: *mut Rusage) -> i32;
        }
        let mut ru = std::mem::MaybeUninit::<Rusage>::zeroed();
        unsafe {
            if getrusage(0, ru.as_mut_ptr()) == 0 {
                let bytes = ru.assume_init().ru_maxrss;
                if bytes > 0 {
                    return Some(bytes as u64);
                }
            }
        }
        None
    }
}

/// Create a live [`ComputeBackend`] matching `request`.
pub fn create_compute_backend(request: BackendRequest) -> Result<Box<dyn ComputeBackend>> {
    match request {
        BackendRequest::Cpu | BackendRequest::Auto => Ok(Box::new(CpuReferenceBackend::detect())),
        BackendRequest::Cuda | BackendRequest::CudaRequired => require_gpu_backend(0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn auto_backend_defaults_to_cpu_reference() {
        let backend = create_compute_backend(BackendRequest::Auto).expect("auto backend");
        assert_eq!(backend.capabilities().backend, BackendKind::CpuReference);
    }

    #[test]
    fn probes_host_capabilities_and_verifies_cuda_fp64_parity_if_present() {
        let caps = discover_all_capabilities();
        assert!(!caps.is_empty());

        let cuda_devs = probe_cuda_devices();
        if !cuda_devs.is_empty() {
            let gpu = CudaComputeBackend::new(0).expect("CUDA device 0 init + PTX JIT");
            let cpu = CpuReferenceBackend::detect();

            // Test non-tile-multiple rectangular and square matrices on live CUDA FP64
            for (m, k, n) in [(17, 29, 13), (64, 64, 64), (192, 192, 192)] {
                let mut a = Matrix64::zeros(m, k);
                let mut b = Matrix64::zeros(k, n);
                for r in 0..m {
                    for c in 0..k {
                        a.set(r, c, ((r * 7 + c * 11 + 1) as f64 * 0.13).sin());
                    }
                }
                for r in 0..k {
                    for c in 0..n {
                        b.set(r, c, ((r * 5 + c * 17 + 3) as f64 * 0.19).cos());
                    }
                }
                let c_cpu = cpu.matmul(&a, &b).expect("cpu matmul");
                let c_gpu = gpu.matmul(&a, &b).expect("cuda gpu matmul");
                let mut max_err = 0.0_f64;
                for r in 0..m {
                    for c in 0..n {
                        max_err = max_err.max((c_cpu.get(r, c) - c_gpu.get(r, c)).abs());
                    }
                }
                assert!(
                    max_err < 1.0e-12,
                    "CUDA FP64 DGEMM mismatch on ({m}x{k}*{n}): max_err={max_err:.3e}"
                );
            }

            // Test matmul_at_b (A^T * B) and row_dot PTX FP64 kernels
            let mut at_src = Matrix64::zeros(41, 19);
            let mut b_src = Matrix64::zeros(41, 19);
            for r in 0..41 {
                for c in 0..19 {
                    at_src.set(r, c, ((r * 3 + c * 11) as f64 * 0.07).sin());
                    b_src.set(r, c, ((r * 5 + c * 7) as f64 * 0.09).cos());
                }
            }
            let atb_cpu = cpu.matmul_at_b(&at_src, &b_src).expect("cpu atb");
            let atb_gpu = gpu.matmul_at_b(&at_src, &b_src).expect("cuda atb");
            for r in 0..19 {
                for c in 0..19 {
                    assert!(
                        (atb_cpu.get(r, c) - atb_gpu.get(r, c)).abs() < 1.0e-12,
                        "CUDA dgemm_at_b mismatch"
                    );
                }
            }
            let rd_cpu = cpu.row_dot(&at_src, &b_src).expect("cpu row_dot");
            let rd_gpu = gpu.row_dot(&at_src, &b_src).expect("cuda row_dot");
            for (x, y) in rd_cpu.iter().zip(rd_gpu.iter()) {
                assert!((x - y).abs() < 1.0e-12, "CUDA row_dot mismatch");
            }
            let tel = gpu.gpu_telemetry().expect("telemetry present");
            assert!(tel.kernel_launches >= 5);
        } else {
            assert!(matches!(
                create_compute_backend(BackendRequest::CudaRequired),
                Err(quantum_types::EngineError::UnsupportedFeature(_))
            ));
        }
    }
}
