//! Direct OS and driver API telemetry probes (NO subprocesses).
//!
//! All `unsafe` FFI in `job-runner` is isolated to this module with `// SAFETY:` comments.

#![allow(unsafe_code)]

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct CpuStaticInfo {
    pub model: Option<String>,
    pub physical_cores: Option<u32>,
    pub logical_threads: Option<u32>,
    pub base_mhz: Option<f64>,
    pub tdp_watts: Option<f64>,
    pub tdp_is_estimated: bool,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ProcessSample {
    pub cpu_time_secs: Option<f64>,
    pub rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
    pub disk_read_bytes: Option<u64>,
    pub disk_write_bytes: Option<u64>,
    pub cpu_cur_mhz: Option<f64>,
    pub sys_ram_total_mb: Option<f64>,
    pub sys_ram_used_mb: Option<f64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GpuSample {
    pub name: Option<String>,
    pub driver_version: Option<String>,
    pub vram_total_mb: Option<f64>,
    pub vram_used_mb: Option<f64>,
    pub sm_clock_mhz: Option<f64>,
    pub utilization_pct: Option<f64>,
    pub temperature_c: Option<f64>,
    pub power_watts: Option<f64>,
    pub total_energy_mj: Option<u64>,
}

/// Probe static CPU name, core count, base frequency, and TDP estimate (or `OPENQC_CPU_TDP_W`).
pub fn probe_cpu_static() -> CpuStaticInfo {
    let logical = std::thread::available_parallelism()
        .map(|n| n.get() as u32)
        .ok();
    let (_, phys) = compute_backend::host_ram_mb_and_physical_cores();
    let model = probe_cpu_model();
    let base_mhz = probe_cpu_base_mhz();
    let (tdp_watts, tdp_is_estimated) = resolve_cpu_tdp(model.as_deref(), phys);
    CpuStaticInfo {
        model,
        physical_cores: phys,
        logical_threads: logical,
        base_mhz,
        tdp_watts,
        tdp_is_estimated,
    }
}

fn resolve_cpu_tdp(model: Option<&str>, physical_cores: Option<u32>) -> (Option<f64>, bool) {
    if let Ok(raw) = std::env::var("OPENQC_CPU_TDP_W")
        && let Ok(v) = raw.trim().parse::<f64>()
        && v.is_finite()
        && v > 0.0
    {
        return (Some(v), false);
    }
    let m = model.unwrap_or("").to_ascii_lowercase();
    let est = if m.contains("5600h") || m.contains("5800h") || m.contains("6800h") {
        45.0
    } else if m.contains("epyc") {
        200.0
    } else if m.contains("xeon") {
        185.0
    } else if m.contains("ryzen 9") || m.contains("i9-") {
        105.0
    } else if m.contains("ryzen 7") || m.contains("i7-") {
        65.0
    } else if let Some(c) = physical_cores {
        (c as f64 * 7.5).clamp(15.0, 280.0)
    } else {
        65.0
    };
    (Some(est), true)
}

/// Sample process CPU time, RSS/peak RSS, disk I/O bytes, CPU MHz, and system RAM (`< 1 ms`).
pub fn sample_process() -> ProcessSample {
    let (sys_ram_total_mb, _) = compute_backend::host_ram_mb_and_physical_cores();
    let sys_ram_used_mb = compute_backend::current_system_ram_used_mb();
    let (cpu_time_secs, rss_mb, peak_rss_mb, disk_read_bytes, disk_write_bytes) =
        probe_process_metrics();
    let cpu_cur_mhz = probe_cpu_cur_mhz();
    ProcessSample {
        cpu_time_secs,
        rss_mb,
        peak_rss_mb,
        disk_read_bytes,
        disk_write_bytes,
        cpu_cur_mhz,
        sys_ram_total_mb,
        sys_ram_used_mb,
    }
}

#[cfg(target_os = "windows")]
mod os_impl {
    use std::ffi::c_void;

    #[repr(C)]
    struct FileTime {
        low: u32,
        high: u32,
    }

    #[repr(C)]
    struct ProcessMemoryCounters {
        cb: u32,
        page_fault_count: u32,
        peak_working_set_size: usize,
        working_set_size: usize,
        quota_peak_paged_pool_usage: usize,
        quota_paged_pool_usage: usize,
        quota_peak_non_paged_pool_usage: usize,
        quota_non_paged_pool_usage: usize,
        pagefile_usage: usize,
        peak_pagefile_usage: usize,
    }

    #[repr(C)]
    struct IoCounters {
        read_operation_count: u64,
        write_operation_count: u64,
        other_operation_count: u64,
        read_transfer_count: u64,
        write_transfer_count: u64,
        other_transfer_count: u64,
    }

    #[repr(C)]
    #[derive(Clone, Copy, Default)]
    struct ProcessorPowerInfo {
        number: u32,
        max_mhz: u32,
        current_mhz: u32,
        mhz_limit: u32,
        max_idle_state: u32,
        current_idle_state: u32,
    }

    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetCurrentProcess() -> *mut c_void;
        fn GetProcessTimes(
            h: *mut c_void,
            creation: *mut FileTime,
            exit: *mut FileTime,
            kernel: *mut FileTime,
            user: *mut FileTime,
        ) -> i32;
        fn K32GetProcessMemoryInfo(h: *mut c_void, pmc: *mut ProcessMemoryCounters, cb: u32)
        -> i32;
        fn GetProcessIoCounters(h: *mut c_void, io: *mut IoCounters) -> i32;
    }

    #[link(name = "advapi32")]
    unsafe extern "system" {
        fn RegOpenKeyExA(
            hkey: usize,
            subkey: *const u8,
            options: u32,
            sam: u32,
            out_key: *mut usize,
        ) -> i32;
        fn RegQueryValueExA(
            hkey: usize,
            val_name: *const u8,
            reserved: *mut u32,
            kind: *mut u32,
            data: *mut u8,
            len: *mut u32,
        ) -> i32;
        fn RegCloseKey(hkey: usize) -> i32;
    }

    #[link(name = "powrprof")]
    unsafe extern "system" {
        fn CallNtPowerInformation(
            info_level: u32,
            in_buf: *const c_void,
            in_len: u32,
            out_buf: *mut c_void,
            out_len: u32,
        ) -> i32;
    }

    const HKEY_LOCAL_MACHINE: usize = 0x8000_0002;
    const KEY_READ: u32 = 0x20019;
    const PROCESSOR_INFORMATION: u32 = 11;

    pub fn probe_cpu_model() -> Option<String> {
        let mut hkey: usize = 0;
        let subkey = b"HARDWARE\\DESCRIPTION\\System\\CentralProcessor\\0\0";
        let val = b"ProcessorNameString\0";
        let mut buf = [0u8; 256];
        let mut len = buf.len() as u32;
        let mut kind: u32 = 0;
        // SAFETY: Read-only Windows registry query into stack buffer; handle closed on exit.
        unsafe {
            if RegOpenKeyExA(HKEY_LOCAL_MACHINE, subkey.as_ptr(), 0, KEY_READ, &mut hkey) != 0 {
                return None;
            }
            let rc = RegQueryValueExA(
                hkey,
                val.as_ptr(),
                std::ptr::null_mut(),
                &mut kind,
                buf.as_mut_ptr(),
                &mut len,
            );
            let _ = RegCloseKey(hkey);
            if rc != 0 || len == 0 {
                return None;
            }
        }
        let slice = &buf[..(len as usize).min(buf.len())];
        let end = slice.iter().position(|&b| b == 0).unwrap_or(slice.len());
        let s = String::from_utf8_lossy(&slice[..end]).trim().to_string();
        if s.is_empty() { None } else { Some(s) }
    }

    fn query_power_info() -> Option<Vec<ProcessorPowerInfo>> {
        let n_cpus = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .clamp(1, 512);
        let mut infos = vec![ProcessorPowerInfo::default(); n_cpus];
        let out_bytes = (infos.len() * std::mem::size_of::<ProcessorPowerInfo>()) as u32;
        // SAFETY: `infos` is properly sized and aligned for `n_cpus` entries of `ProcessorPowerInfo`.
        let status = unsafe {
            CallNtPowerInformation(
                PROCESSOR_INFORMATION,
                std::ptr::null(),
                0,
                infos.as_mut_ptr().cast::<c_void>(),
                out_bytes,
            )
        };
        if status == 0 { Some(infos) } else { None }
    }

    pub fn probe_cpu_base_mhz() -> Option<f64> {
        query_power_info()?
            .into_iter()
            .map(|p| f64::from(p.max_mhz))
            .filter(|&v| v > 0.0)
            .reduce(f64::max)
    }

    pub fn probe_cpu_cur_mhz() -> Option<f64> {
        let infos = query_power_info()?;
        let mut sum = 0.0;
        let mut cnt = 0usize;
        for p in infos {
            if p.current_mhz > 0 {
                sum += f64::from(p.current_mhz);
                cnt += 1;
            }
        }
        if cnt > 0 {
            Some(sum / cnt as f64)
        } else {
            None
        }
    }

    #[allow(clippy::type_complexity)]
    pub fn probe_process_metrics() -> (
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<u64>,
        Option<u64>,
    ) {
        let mut c = FileTime { low: 0, high: 0 };
        let mut e = FileTime { low: 0, high: 0 };
        let mut k = FileTime { low: 0, high: 0 };
        let mut u = FileTime { low: 0, high: 0 };
        let mut pmc = ProcessMemoryCounters {
            cb: std::mem::size_of::<ProcessMemoryCounters>() as u32,
            page_fault_count: 0,
            peak_working_set_size: 0,
            working_set_size: 0,
            quota_peak_paged_pool_usage: 0,
            quota_paged_pool_usage: 0,
            quota_peak_non_paged_pool_usage: 0,
            quota_non_paged_pool_usage: 0,
            pagefile_usage: 0,
            peak_pagefile_usage: 0,
        };
        let mut io = IoCounters {
            read_operation_count: 0,
            write_operation_count: 0,
            other_operation_count: 0,
            read_transfer_count: 0,
            write_transfer_count: 0,
            other_transfer_count: 0,
        };
        // SAFETY: Standard Win32 queries on the current process pseudo-handle into stack structs.
        unsafe {
            let h = GetCurrentProcess();
            let cpu_secs = if GetProcessTimes(h, &mut c, &mut e, &mut k, &mut u) != 0 {
                let k100 = (u64::from(k.high) << 32) | u64::from(k.low);
                let u100 = (u64::from(u.high) << 32) | u64::from(u.low);
                Some((k100.saturating_add(u100)) as f64 * 1.0e-7)
            } else {
                None
            };
            let (rss, peak) = if K32GetProcessMemoryInfo(h, &mut pmc, pmc.cb) != 0 {
                (
                    Some(pmc.working_set_size as f64 / (1024.0 * 1024.0)),
                    Some(pmc.peak_working_set_size as f64 / (1024.0 * 1024.0)),
                )
            } else {
                (None, None)
            };
            let (rb, wb) = if GetProcessIoCounters(h, &mut io) != 0 {
                (Some(io.read_transfer_count), Some(io.write_transfer_count))
            } else {
                (None, None)
            };
            (cpu_secs, rss, peak, rb, wb)
        }
    }
}

#[cfg(target_os = "linux")]
mod os_impl {
    use std::fs;

    pub fn probe_cpu_model() -> Option<String> {
        let txt = fs::read_to_string("/proc/cpuinfo").ok()?;
        for line in txt.lines() {
            if line.starts_with("model name")
                && let Some((_, v)) = line.split_once(':')
            {
                let s = v.trim().to_string();
                if !s.is_empty() {
                    return Some(s);
                }
            }
        }
        None
    }

    pub fn probe_cpu_base_mhz() -> Option<f64> {
        fs::read_to_string("/sys/devices/system/cpu/cpu0/cpufreq/cpuinfo_max_freq")
            .ok()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .map(|khz| khz / 1000.0)
            .or_else(probe_cpu_cur_mhz)
    }

    pub fn probe_cpu_cur_mhz() -> Option<f64> {
        if let Ok(txt) = fs::read_to_string("/proc/cpuinfo") {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for line in txt.lines() {
                if line.starts_with("cpu MHz")
                    && let Some((_, v)) = line.split_once(':')
                    && let Ok(mhz) = v.trim().parse::<f64>()
                {
                    sum += mhz;
                    cnt += 1;
                }
            }
            if cnt > 0 {
                return Some(sum / cnt as f64);
            }
        }
        None
    }

    #[allow(clippy::type_complexity)]
    pub fn probe_process_metrics() -> (
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<u64>,
        Option<u64>,
    ) {
        let mut rss = None;
        let mut peak = None;
        if let Ok(st) = fs::read_to_string("/proc/self/status") {
            for line in st.lines() {
                if let Some(rest) = line.strip_prefix("VmRSS:")
                    && let Some(kb) = rest
                        .split_whitespace()
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                {
                    rss = Some(kb / 1024.0);
                } else if let Some(rest) = line.strip_prefix("VmHWM:")
                    && let Some(kb) = rest
                        .split_whitespace()
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                {
                    peak = Some(kb / 1024.0);
                }
            }
        }
        let mut rbytes = None;
        let mut wbytes = None;
        if let Ok(io) = fs::read_to_string("/proc/self/io") {
            for line in io.lines() {
                if let Some(rest) = line.strip_prefix("read_bytes:") {
                    rbytes = rest.trim().parse::<u64>().ok();
                } else if let Some(rest) = line.strip_prefix("write_bytes:") {
                    wbytes = rest.trim().parse::<u64>().ok();
                }
            }
        }
        // `/proc/self/stat` fields 14 (utime) and 15 (stime) in clock ticks (typically 100 Hz)
        let cpu_secs = fs::read_to_string("/proc/self/stat").ok().and_then(|s| {
            let end = s.rfind(')')?;
            let fields: Vec<&str> = s[end + 2..].split_whitespace().collect();
            let utime = fields.get(11)?.parse::<f64>().ok()?;
            let stime = fields.get(12)?.parse::<f64>().ok()?;
            Some((utime + stime) / 100.0)
        });
        (cpu_secs, rss, peak, rbytes, wbytes)
    }
}

#[cfg(not(any(target_os = "windows", target_os = "linux")))]
mod os_impl {
    pub fn probe_cpu_model() -> Option<String> {
        None
    }
    pub fn probe_cpu_base_mhz() -> Option<f64> {
        None
    }
    pub fn probe_cpu_cur_mhz() -> Option<f64> {
        None
    }
    #[allow(clippy::type_complexity)]
    pub fn probe_process_metrics() -> (
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<u64>,
        Option<u64>,
    ) {
        (None, None, None, None, None)
    }
}

pub use os_impl::{probe_cpu_base_mhz, probe_cpu_cur_mhz, probe_cpu_model, probe_process_metrics};

/// Dynamic NVML loader (`nvml.dll` on Windows, `libnvidia-ml.so.1` on Linux).
pub struct NvmlProbe {
    _lib: usize,
    device: usize,
    fn_shutdown: unsafe extern "C" fn() -> i32,
    fn_get_name: unsafe extern "C" fn(usize, *mut u8, u32) -> i32,
    fn_get_driver: unsafe extern "C" fn(*mut u8, u32) -> i32,
    fn_get_mem: unsafe extern "C" fn(usize, *mut NvmlMemory) -> i32,
    fn_get_clock: Option<unsafe extern "C" fn(usize, u32, *mut u32) -> i32>,
    fn_get_util: Option<unsafe extern "C" fn(usize, *mut NvmlUtil) -> i32>,
    fn_get_temp: Option<unsafe extern "C" fn(usize, u32, *mut u32) -> i32>,
    fn_get_power: Option<unsafe extern "C" fn(usize, *mut u32) -> i32>,
    fn_get_energy: Option<unsafe extern "C" fn(usize, *mut u64) -> i32>,
}

#[repr(C)]
struct NvmlMemory {
    total: u64,
    free: u64,
    used: u64,
}

#[repr(C)]
struct NvmlUtil {
    gpu: u32,
    memory: u32,
}

impl NvmlProbe {
    #[cfg(target_os = "windows")]
    pub fn try_open() -> Option<Self> {
        use std::ffi::c_void;
        #[link(name = "kernel32")]
        unsafe extern "system" {
            fn LoadLibraryA(name: *const u8) -> *mut c_void;
            fn GetProcAddress(module: *mut c_void, name: *const u8) -> *mut c_void;
        }
        // SAFETY: Dynamic lookup of standard NVML C symbols; returns `None` if absent.
        unsafe {
            let lib = LoadLibraryA(c"nvml.dll".as_ptr().cast::<u8>());
            if lib.is_null() {
                return None;
            }
            let sym = |s: &std::ffi::CStr| -> *mut c_void {
                GetProcAddress(lib, s.as_ptr().cast::<u8>())
            };
            let init_p = sym(c"nvmlInit_v2");
            let shut_p = sym(c"nvmlShutdown");
            let dev_p = sym(c"nvmlDeviceGetHandleByIndex_v2");
            let name_p = sym(c"nvmlDeviceGetName");
            let drv_p = sym(c"nvmlSystemGetDriverVersion");
            let mem_p = sym(c"nvmlDeviceGetMemoryInfo");
            if init_p.is_null()
                || shut_p.is_null()
                || dev_p.is_null()
                || name_p.is_null()
                || drv_p.is_null()
                || mem_p.is_null()
            {
                return None;
            }
            let fn_init = std::mem::transmute::<*mut c_void, unsafe extern "C" fn() -> i32>(init_p);
            let fn_shutdown =
                std::mem::transmute::<*mut c_void, unsafe extern "C" fn() -> i32>(shut_p);
            let fn_dev = std::mem::transmute::<
                *mut c_void,
                unsafe extern "C" fn(u32, *mut usize) -> i32,
            >(dev_p);
            if fn_init() != 0 {
                return None;
            }
            let mut device = 0usize;
            if fn_dev(0, &mut device) != 0 {
                let _ = fn_shutdown();
                return None;
            }
            let opt_sym = |s: &std::ffi::CStr| {
                let p = sym(s);
                if p.is_null() { None } else { Some(p) }
            };
            Some(Self {
                _lib: lib as usize,
                device,
                fn_shutdown,
                fn_get_name: std::mem::transmute::<
                    *mut c_void,
                    unsafe extern "C" fn(usize, *mut u8, u32) -> i32,
                >(name_p),
                fn_get_driver: std::mem::transmute::<
                    *mut c_void,
                    unsafe extern "C" fn(*mut u8, u32) -> i32,
                >(drv_p),
                fn_get_mem: std::mem::transmute::<
                    *mut c_void,
                    unsafe extern "C" fn(usize, *mut NvmlMemory) -> i32,
                >(mem_p),
                fn_get_clock: opt_sym(c"nvmlDeviceGetClockInfo").map(|p| {
                    std::mem::transmute::<
                        *mut c_void,
                        unsafe extern "C" fn(usize, u32, *mut u32) -> i32,
                    >(p)
                }),
                fn_get_util: opt_sym(c"nvmlDeviceGetUtilizationRates").map(|p| {
                    std::mem::transmute::<
                        *mut c_void,
                        unsafe extern "C" fn(usize, *mut NvmlUtil) -> i32,
                    >(p)
                }),
                fn_get_temp: opt_sym(c"nvmlDeviceGetTemperature").map(|p| {
                    std::mem::transmute::<
                        *mut c_void,
                        unsafe extern "C" fn(usize, u32, *mut u32) -> i32,
                    >(p)
                }),
                fn_get_power:
                    opt_sym(c"nvmlDeviceGetPowerUsage").map(|p| {
                        std::mem::transmute::<
                            *mut c_void,
                            unsafe extern "C" fn(usize, *mut u32) -> i32,
                        >(p)
                    }),
                fn_get_energy:
                    opt_sym(c"nvmlDeviceGetTotalEnergyConsumption").map(|p| {
                        std::mem::transmute::<
                            *mut c_void,
                            unsafe extern "C" fn(usize, *mut u64) -> i32,
                        >(p)
                    }),
            })
        }
    }

    #[cfg(not(target_os = "windows"))]
    pub fn try_open() -> Option<Self> {
        None
    }

    pub fn sample(&self) -> GpuSample {
        let mut name_buf = [0u8; 96];
        let mut drv_buf = [0u8; 80];
        let mut mem = NvmlMemory {
            total: 0,
            free: 0,
            used: 0,
        };
        let mut sm_mhz = None;
        let mut util_pct = None;
        let mut temp_c = None;
        let mut power_w = None;
        let mut energy_mj = None;
        // SAFETY: Valid NVML device handle initialized by `try_open()`; buffers match NVML API sizes.
        unsafe {
            let name = if (self.fn_get_name)(self.device, name_buf.as_mut_ptr(), 96) == 0 {
                let end = name_buf.iter().position(|&b| b == 0).unwrap_or(96);
                Some(String::from_utf8_lossy(&name_buf[..end]).trim().to_string())
            } else {
                None
            };
            let driver_version = if (self.fn_get_driver)(drv_buf.as_mut_ptr(), 80) == 0 {
                let end = drv_buf.iter().position(|&b| b == 0).unwrap_or(80);
                Some(String::from_utf8_lossy(&drv_buf[..end]).trim().to_string())
            } else {
                None
            };
            let (vram_total_mb, vram_used_mb) = if (self.fn_get_mem)(self.device, &mut mem) == 0 {
                (
                    Some(mem.total as f64 / (1024.0 * 1024.0)),
                    Some(mem.used as f64 / (1024.0 * 1024.0)),
                )
            } else {
                (None, None)
            };
            if let Some(f) = self.fn_get_clock {
                let mut clk = 0u32;
                if f(self.device, 1, &mut clk) == 0 {
                    sm_mhz = Some(f64::from(clk));
                }
            }
            if let Some(f) = self.fn_get_util {
                let mut u = NvmlUtil { gpu: 0, memory: 0 };
                if f(self.device, &mut u) == 0 {
                    util_pct = Some(f64::from(u.gpu));
                }
            }
            if let Some(f) = self.fn_get_temp {
                let mut t = 0u32;
                if f(self.device, 0, &mut t) == 0 {
                    temp_c = Some(f64::from(t));
                }
            }
            if let Some(f) = self.fn_get_power {
                let mut mw = 0u32;
                if f(self.device, &mut mw) == 0 {
                    power_w = Some(f64::from(mw) / 1000.0);
                }
            }
            if let Some(f) = self.fn_get_energy {
                let mut mj = 0u64;
                if f(self.device, &mut mj) == 0 {
                    energy_mj = Some(mj);
                }
            }
            GpuSample {
                name,
                driver_version,
                vram_total_mb,
                vram_used_mb,
                sm_clock_mhz: sm_mhz,
                utilization_pct: util_pct,
                temperature_c: temp_c,
                power_watts: power_w,
                total_energy_mj: energy_mj,
            }
        }
    }
}

impl Drop for NvmlProbe {
    fn drop(&mut self) {
        // SAFETY: `self` was created by successful `nvmlInit_v2`.
        unsafe {
            let _ = (self.fn_shutdown)();
        }
    }
}
