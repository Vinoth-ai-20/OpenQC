#![forbid(unsafe_code)]

use std::fs::OpenOptions;
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

#[derive(Debug, Clone, Default)]
pub struct HardwareSnapshot {
    pub cpu_model: Option<String>,
    pub cpu_physical_cores: Option<u32>,
    pub cpu_logical_threads: Option<u32>,
    pub cpu_max_mhz: Option<f64>,
    pub gpu_name: Option<String>,
    pub gpu_cores_or_sms: Option<u32>,
    pub gpu_max_mhz: Option<f64>,
    pub gpu_vram_total_mb: Option<f64>,
    pub gpu_power_limit_w: Option<f64>,
    pub system_ram_total_mb: Option<f64>,
    pub cpu_tdp_watts: Option<f64>,
    pub has_windows_hwmon_power: bool,
}

#[derive(Debug, Clone)]
pub struct JobTelemetryReport {
    pub job_id: u64,
    pub job_name: String,
    pub engine_id: String,
    pub backend: String,
    pub status_label: String,
    pub requested_nproc: Option<u32>,
    pub start_time: SystemTime,
    pub end_time: SystemTime,
    pub wall_secs: f64,
    pub hardware: HardwareSnapshot,
    pub has_nvidia_telemetry: bool,
    pub peak_cpu_mhz: Option<f64>,
    pub avg_cpu_mhz: Option<f64>,
    pub peak_process_ram_mb: Option<f64>,
    pub peak_system_ram_used_mb: Option<f64>,
    pub cpu_peak_watts: Option<f64>,
    pub cpu_avg_watts: Option<f64>,
    pub cpu_energy_joules: Option<f64>,
    pub cpu_power_is_estimated: bool,
    pub peak_gpu_mhz: Option<f64>,
    pub peak_gpu_vram_mb: Option<f64>,
    pub gpu_peak_watts: Option<f64>,
    pub gpu_avg_watts: Option<f64>,
    pub gpu_energy_joules: Option<f64>,
    pub sample_count: usize,
}

#[derive(Debug, Clone, Default)]
struct TelemetrySamples {
    hardware: HardwareSnapshot,
    cpu_mhz_sum: f64,
    cpu_mhz_cnt: usize,
    peak_cpu_mhz: Option<f64>,
    peak_process_ram_mb: Option<f64>,
    peak_system_ram_used_mb: Option<f64>,
    cpu_peak_watts: Option<f64>,
    cpu_watts_sum: f64,
    cpu_watts_cnt: usize,
    cpu_energy_joules: f64,
    cpu_power_is_estimated: bool,
    sample_count: usize,
}

#[derive(Debug)]
pub struct TelemetryHandle {
    pub job_id: u64,
    pub job_name: String,
    pub engine_id: String,
    pub backend: String,
    pub pid: Option<u32>,
    pub requested_nproc: Option<u32>,
    pub start_time: SystemTime,
    pub stop_flag: Arc<AtomicBool>,
    wake_tx: mpsc::Sender<()>,
    samples: Arc<Mutex<TelemetrySamples>>,
}

#[derive(Debug, Clone)]
pub struct CompletedTelemetry {
    pub job_id: u64,
    pub report: JobTelemetryReport,
    pub lines: Vec<String>,
}

/// Spawns a low-overhead background sampler (`400 ms` interval) that probes host CPU/GPU topology,
/// frequencies, process Working Set / RSS, and system RAM using direct OS APIs (never spawning
/// subprocesses). Stopping telemetry never waits for an in-flight probe.
pub fn spawn_job_telemetry_sampler(
    job_id: u64,
    job_name: String,
    engine_id: String,
    backend: String,
    pid: Option<u32>,
    requested_nproc: Option<u32>,
) -> TelemetryHandle {
    spawn_job_telemetry_sampler_inner(
        job_id,
        job_name,
        engine_id,
        backend,
        pid,
        requested_nproc,
        None,
    )
}

fn spawn_job_telemetry_sampler_inner(
    job_id: u64,
    job_name: String,
    engine_id: String,
    backend: String,
    pid: Option<u32>,
    requested_nproc: Option<u32>,
    #[cfg(test)] extra_probe_hook: Option<Arc<dyn Fn() + Send + Sync>>,
    #[cfg(not(test))] extra_probe_hook: Option<()>,
) -> TelemetryHandle {
    let stop_flag = Arc::new(AtomicBool::new(false));
    let stop_worker = Arc::clone(&stop_flag);
    let start_time = SystemTime::now();
    let (wake_tx, wake_rx) = mpsc::channel::<()>();

    let use_gpu_probes = !backend.eq_ignore_ascii_case("CpuReference");
    let samples = Arc::new(Mutex::new(TelemetrySamples::default()));
    let samples_worker = Arc::clone(&samples);

    thread::spawn(move || {
        let hardware = probe_hardware_snapshot(use_gpu_probes);
        if !stop_worker.load(Ordering::Acquire)
            && let Ok(mut st) = samples_worker.lock()
        {
            st.hardware = hardware.clone();
        }
        let initial_rapl_uj = read_linux_rapl_energy_uj();
        let mut prev_rapl_uj = initial_rapl_uj;
        let current_pid = pid;
        let mut last_sample_time = Instant::now();

        loop {
            if stop_worker.load(Ordering::Acquire) {
                return;
            }
            let now = Instant::now();
            let dt_secs = now.duration_since(last_sample_time).as_secs_f64().max(0.05);
            last_sample_time = now;

            #[cfg(test)]
            if let Some(hook) = &extra_probe_hook {
                hook();
            }
            #[cfg(not(test))]
            let _ = &extra_probe_hook;

            if stop_worker.load(Ordering::Acquire) {
                return;
            }

            let cur_mhz = sample_cpu_current_mhz(hardware.cpu_max_mhz);
            let cur_sys_used = sample_system_ram_used_mb(hardware.system_ram_total_mb);
            let cur_proc_mb = current_pid.and_then(sample_process_ram_mb);
            let cur_rapl = read_linux_rapl_energy_uj();

            if !stop_worker.load(Ordering::Acquire)
                && let Ok(mut st) = samples_worker.lock()
            {
                st.sample_count += 1;
                if let Some(mhz) = cur_mhz {
                    st.cpu_mhz_sum += mhz;
                    st.cpu_mhz_cnt += 1;
                    st.peak_cpu_mhz = Some(st.peak_cpu_mhz.map_or(mhz, |p| p.max(mhz)));
                }
                if let Some(sys_used_mb) = cur_sys_used {
                    st.peak_system_ram_used_mb = Some(
                        st.peak_system_ram_used_mb
                            .map_or(sys_used_mb, |v| v.max(sys_used_mb)),
                    );
                }
                if let Some(proc_mb) = cur_proc_mb {
                    st.peak_process_ram_mb =
                        Some(st.peak_process_ram_mb.map_or(proc_mb, |v| v.max(proc_mb)));
                }
                if let Some(cur_uj) = cur_rapl {
                    if let Some(prev_uj) = prev_rapl_uj
                        && cur_uj >= prev_uj
                    {
                        let dj = (cur_uj - prev_uj) as f64 / 1_000_000.0;
                        let w = dj / dt_secs;
                        st.cpu_energy_joules += dj;
                        st.cpu_watts_sum += w;
                        st.cpu_watts_cnt += 1;
                        st.cpu_peak_watts = Some(st.cpu_peak_watts.map_or(w, |p| p.max(w)));
                        st.cpu_power_is_estimated = false;
                    }
                    prev_rapl_uj = Some(cur_uj);
                }
            }

            match wake_rx.recv_timeout(Duration::from_millis(400)) {
                Ok(()) | Err(mpsc::RecvTimeoutError::Disconnected) => return,
                Err(mpsc::RecvTimeoutError::Timeout) => {}
            }
        }
    });

    TelemetryHandle {
        job_id,
        job_name,
        engine_id,
        backend,
        pid,
        requested_nproc,
        start_time,
        stop_flag,
        wake_tx,
        samples,
    }
}

/// Signal the background telemetry thread to stop and immediately build the report from
/// already-collected samples without waiting for any in-flight probe.
pub fn finalize_telemetry_now(
    handle: &TelemetryHandle,
    status_label: &str,
    wall_secs: f64,
    pid: Option<u32>,
) -> CompletedTelemetry {
    handle.stop_flag.store(true, Ordering::Release);
    let _ = handle.wake_tx.send(());

    let st = handle.samples.lock().map(|g| g.clone()).unwrap_or_default();
    let peak_process_ram_mb = st
        .peak_process_ram_mb
        .or_else(|| pid.or(handle.pid).and_then(sample_process_ram_mb));

    let final_report = build_final_report(
        handle.job_id,
        &handle.job_name,
        &handle.engine_id,
        &handle.backend,
        status_label,
        handle.requested_nproc,
        handle.start_time,
        wall_secs,
        &st.hardware,
        false,
        st.peak_cpu_mhz,
        st.cpu_mhz_sum,
        st.cpu_mhz_cnt,
        peak_process_ram_mb,
        st.peak_system_ram_used_mb,
        st.cpu_peak_watts,
        st.cpu_watts_sum,
        st.cpu_watts_cnt,
        st.cpu_energy_joules,
        st.cpu_power_is_estimated,
        None,
        None,
        None,
        0.0,
        0,
        0.0,
        st.sample_count,
    );
    let lines = format_report_lines(&final_report);
    CompletedTelemetry {
        job_id: handle.job_id,
        report: final_report,
        lines,
    }
}

#[allow(clippy::too_many_arguments)]
fn build_final_report(
    job_id: u64,
    job_name: &str,
    engine_id: &str,
    backend: &str,
    status_label: &str,
    requested_nproc: Option<u32>,
    start_time: SystemTime,
    wall_secs: f64,
    hardware: &HardwareSnapshot,
    has_nvidia_telemetry: bool,
    peak_cpu_mhz: Option<f64>,
    cpu_mhz_sum: f64,
    cpu_mhz_cnt: usize,
    peak_process_ram_mb: Option<f64>,
    peak_system_ram_used_mb: Option<f64>,
    cpu_peak_watts: Option<f64>,
    cpu_watts_sum: f64,
    cpu_watts_cnt: usize,
    cpu_energy_joules: f64,
    cpu_power_is_estimated: bool,
    gpu_mhz_peak: Option<f64>,
    gpu_vram_peak: Option<f64>,
    gpu_peak_watts: Option<f64>,
    gpu_watts_sum: f64,
    gpu_watts_cnt: usize,
    gpu_energy_joules: f64,
    sample_count: usize,
) -> JobTelemetryReport {
    JobTelemetryReport {
        job_id,
        job_name: job_name.to_string(),
        engine_id: engine_id.to_string(),
        backend: backend.to_string(),
        status_label: status_label.to_string(),
        requested_nproc,
        start_time,
        end_time: SystemTime::now(),
        wall_secs,
        hardware: hardware.clone(),
        has_nvidia_telemetry,
        peak_cpu_mhz: peak_cpu_mhz.or(hardware.cpu_max_mhz),
        avg_cpu_mhz: if cpu_mhz_cnt > 0 {
            Some(cpu_mhz_sum / cpu_mhz_cnt as f64)
        } else {
            hardware.cpu_max_mhz
        },
        peak_process_ram_mb,
        peak_system_ram_used_mb,
        cpu_peak_watts,
        cpu_avg_watts: if cpu_watts_cnt > 0 {
            Some(cpu_watts_sum / cpu_watts_cnt as f64)
        } else {
            None
        },
        cpu_energy_joules: if cpu_watts_cnt > 0 {
            Some(cpu_energy_joules)
        } else {
            None
        },
        cpu_power_is_estimated: cpu_power_is_estimated && cpu_watts_cnt > 0,
        peak_gpu_mhz: gpu_mhz_peak.or(hardware.gpu_max_mhz),
        peak_gpu_vram_mb: gpu_vram_peak,
        gpu_peak_watts,
        gpu_avg_watts: if gpu_watts_cnt > 0 {
            Some(gpu_watts_sum / gpu_watts_cnt as f64)
        } else {
            None
        },
        gpu_energy_joules: if gpu_watts_cnt > 0 {
            Some(gpu_energy_joules)
        } else {
            None
        },
        sample_count,
    }
}

/// Formats `SystemTime` into `YYYY-MM-DD HH:MM:SS UTC` using Howard Hinnant's
/// proleptic Gregorian civil calendar formula without external dependencies.
pub fn format_system_time_utc(time: SystemTime) -> String {
    let secs = time
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let days = secs.div_euclid(86_400);
    let tod = secs.rem_euclid(86_400);

    let hour = tod / 3_600;
    let minute = (tod % 3_600) / 60;
    let second = tod % 60;

    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = mp + if mp < 10 { 3 } else { -9 };
    let year = y + if m <= 2 { 1 } else { 0 };

    format!("{year:04}-{m:02}-{d:02} {hour:02}:{minute:02}:{second:02} UTC")
}

pub fn format_duration_hms(secs: f64) -> String {
    let total_ms = (secs.max(0.0) * 1000.0).round() as u64;
    let s = total_ms / 1000;
    let ms = total_ms % 1000;
    let h = s / 3600;
    let m = (s % 3600) / 60;
    let rem_s = s % 60;
    format!("{h:02}:{m:02}:{rem_s:02}.{ms:03} ({secs:.3} s)")
}

pub fn format_report_lines(report: &JobTelemetryReport) -> Vec<String> {
    let hw = &report.hardware;
    let opt_str = |v: &Option<String>| v.clone().unwrap_or_else(|| "N/A".to_string());
    let opt_u32 = |v: Option<u32>| v.map_or_else(|| "N/A".to_string(), |n| n.to_string());
    let opt_mhz = |v: Option<f64>| v.map_or_else(|| "N/A".to_string(), |f| format!("{f:.0} MHz"));
    let opt_mb = |v: Option<f64>| {
        v.map_or_else(
            || "N/A".to_string(),
            |mb| {
                if mb >= 1024.0 {
                    format!("{mb:.1} MB ({:.2} GB)", mb / 1024.0)
                } else {
                    format!("{mb:.1} MB")
                }
            },
        )
    };
    let tdp_label = hw
        .cpu_tdp_watts
        .map_or_else(|| "est.".to_string(), |t| format!("est. {t:.0}W TDP"));
    let opt_cpu_peak_w = |v: Option<f64>| {
        v.map_or_else(
            || "N/A (OS sensor unexposed)".to_string(),
            |w| {
                if report.cpu_power_is_estimated {
                    format!("{w:.2} W ({tdp_label})")
                } else {
                    format!("{w:.2} W")
                }
            },
        )
    };
    let opt_cpu_avg_w = |v: Option<f64>| {
        v.map_or_else(
            || "N/A (OS sensor unexposed)".to_string(),
            |w| {
                if report.cpu_power_is_estimated {
                    format!("{w:.2} W (est.)")
                } else {
                    format!("{w:.2} W")
                }
            },
        )
    };
    let opt_cpu_j = |v: Option<f64>| {
        v.map_or_else(
            || "N/A (OS sensor unexposed)".to_string(),
            |j| {
                if report.cpu_power_is_estimated {
                    format!("{j:.2} J ({:.5} Wh, est.)", j / 3600.0)
                } else {
                    format!("{j:.2} J ({:.5} Wh)", j / 3600.0)
                }
            },
        )
    };
    let no_gpu_str = if report.has_nvidia_telemetry {
        "N/A (OS sensor unexposed)"
    } else {
        "N/A (No NVIDIA telemetry)"
    };
    let opt_gpu_w =
        |v: Option<f64>| v.map_or_else(|| no_gpu_str.to_string(), |w| format!("{w:.2} W"));
    let opt_gpu_j = |v: Option<f64>| {
        v.map_or_else(
            || no_gpu_str.to_string(),
            |j| format!("{j:.2} J ({:.5} Wh)", j / 3600.0),
        )
    };

    let combined_energy_j = match (report.cpu_energy_joules, report.gpu_energy_joules) {
        (Some(c), Some(g)) => Some(c + g),
        (Some(c), None) => Some(c),
        (None, Some(g)) => Some(g),
        (None, None) => None,
    };

    vec![
        String::new(),
        "=============================================================================="
            .to_string(),
        "                OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT                 "
            .to_string(),
        "=============================================================================="
            .to_string(),
        format!(
            " Job ID / Name       : #{} | {}",
            report.job_id, report.job_name
        ),
        format!(
            " Engine / Backend    : {} ({}) | Status: {}",
            report.engine_id, report.backend, report.status_label
        ),
        format!(
            " Start Date & Time   : {}",
            format_system_time_utc(report.start_time)
        ),
        format!(
            " End Date & Time     : {}",
            format_system_time_utc(report.end_time)
        ),
        format!(
            " Wall-Clock Duration : {}",
            format_duration_hms(report.wall_secs)
        ),
        "------------------------------------------------------------------------------"
            .to_string(),
        format!(" CPU Model           : {}", opt_str(&hw.cpu_model)),
        format!(
            " CPU Cores / Threads : {} physical cores / {} logical threads (job requested: {})",
            opt_u32(hw.cpu_physical_cores),
            opt_u32(hw.cpu_logical_threads),
            opt_u32(report.requested_nproc),
        ),
        format!(
            " CPU Frequency       : Peak {} | Avg {} | Max Base {}",
            opt_mhz(report.peak_cpu_mhz),
            opt_mhz(report.avg_cpu_mhz),
            opt_mhz(hw.cpu_max_mhz),
        ),
        format!(
            " Memory Consumed     : Peak Working Set {} | Peak System RAM Used {} / Host RAM {}",
            opt_mb(report.peak_process_ram_mb),
            opt_mb(report.peak_system_ram_used_mb),
            opt_mb(hw.system_ram_total_mb),
        ),
        format!(
            " CPU Power & Energy  : Peak {} | Avg {} | Energy {}",
            opt_cpu_peak_w(report.cpu_peak_watts),
            opt_cpu_avg_w(report.cpu_avg_watts),
            opt_cpu_j(report.cpu_energy_joules),
        ),
        "------------------------------------------------------------------------------"
            .to_string(),
        format!(" GPU Adapter         : {}", opt_str(&hw.gpu_name)),
        format!(
            " GPU Cores / VRAM    : {} cores/SMs | Device Peak VRAM {} / Total {}",
            opt_u32(hw.gpu_cores_or_sms),
            if report.has_nvidia_telemetry {
                opt_mb(report.peak_gpu_vram_mb)
            } else {
                "N/A (No NVIDIA telemetry)".to_string()
            },
            opt_mb(hw.gpu_vram_total_mb),
        ),
        format!(
            " GPU Frequency       : Peak {} | Max Clock {}",
            if report.has_nvidia_telemetry {
                opt_mhz(report.peak_gpu_mhz)
            } else {
                "N/A (No NVIDIA telemetry)".to_string()
            },
            opt_mhz(hw.gpu_max_mhz),
        ),
        format!(
            " GPU Power & Energy  : Device Peak {} | Device Avg {} | Power Limit {} | Energy {}",
            opt_gpu_w(report.gpu_peak_watts),
            opt_gpu_w(report.gpu_avg_watts),
            opt_gpu_w(hw.gpu_power_limit_w),
            opt_gpu_j(report.gpu_energy_joules),
        ),
        "------------------------------------------------------------------------------"
            .to_string(),
        format!(
            " Measured Energy Sum : {} (sampled {} intervals @ {} ms{})",
            opt_gpu_j(combined_energy_j),
            report.sample_count,
            if report.sample_count > 0 && report.wall_secs > 0.0 {
                ((report.wall_secs * 1000.0) / report.sample_count as f64)
                    .round()
                    .max(1.0) as u64
            } else {
                400
            },
            if report.cpu_power_is_estimated {
                if report.gpu_energy_joules.is_some() {
                    ", GPU measured + CPU est."
                } else {
                    ", CPU est. TDP model"
                }
            } else {
                ""
            },
        ),
        "=============================================================================="
            .to_string(),
    ]
}

pub fn append_telemetry_lines_to_log(output_path: &Path, lines: &[String]) {
    if let Some(parent) = output_path.parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    if let Ok(mut file) = OpenOptions::new()
        .create(true)
        .append(true)
        .open(output_path)
    {
        for line in lines {
            let _ = writeln!(file, "{line}");
        }
    }
}

fn probe_hardware_snapshot(include_gpu: bool) -> HardwareSnapshot {
    static CPU_HW_CACHE: std::sync::OnceLock<HardwareSnapshot> = std::sync::OnceLock::new();
    static GPU_HW_CACHE: std::sync::OnceLock<HardwareSnapshot> = std::sync::OnceLock::new();
    let base = CPU_HW_CACHE
        .get_or_init(|| {
            let mut snap = HardwareSnapshot {
                cpu_logical_threads: std::thread::available_parallelism()
                    .ok()
                    .map(|n| n.get() as u32),
                ..Default::default()
            };

            #[cfg(target_os = "windows")]
            probe_windows_topology(&mut snap);

            #[cfg(target_os = "linux")]
            probe_linux_topology(&mut snap);

            #[cfg(target_os = "macos")]
            probe_macos_topology(&mut snap);

            snap
        })
        .clone();
    if !include_gpu {
        return base;
    }
    GPU_HW_CACHE
        .get_or_init(|| {
            let mut snap = base;
            probe_cuda_static(&mut snap);
            snap
        })
        .clone()
}

#[cfg(target_os = "windows")]
fn probe_windows_topology(snap: &mut HardwareSnapshot) {
    let (ram_mb, cores) = compute_backend::host_ram_mb_and_physical_cores();
    if ram_mb.is_some() {
        snap.system_ram_total_mb = ram_mb;
    }
    if cores.is_some() {
        snap.cpu_physical_cores = cores;
    }
    if let Ok(proc_id) = std::env::var("PROCESSOR_IDENTIFIER")
        && !proc_id.trim().is_empty()
    {
        snap.cpu_model = Some(proc_id.trim().to_string());
    }
    snap.cpu_tdp_watts = Some(estimate_cpu_tdp_watts(
        snap.cpu_model.as_deref(),
        snap.cpu_physical_cores,
    ));
}

#[cfg(target_os = "linux")]
fn probe_linux_topology(snap: &mut HardwareSnapshot) {
    if let Ok(cpuinfo) = std::fs::read_to_string("/proc/cpuinfo") {
        let mut physical_cores = None;
        for line in cpuinfo.lines() {
            if let Some((k, v)) = line.split_once(':') {
                let k = k.trim();
                let v = v.trim();
                if k == "model name" && snap.cpu_model.is_none() {
                    snap.cpu_model = Some(v.to_string());
                } else if k == "cpu cores" && physical_cores.is_none() {
                    physical_cores = v.parse::<u32>().ok();
                } else if k == "cpu MHz"
                    && let Ok(mhz) = v.parse::<f64>()
                {
                    snap.cpu_max_mhz = Some(snap.cpu_max_mhz.map_or(mhz, |p| p.max(mhz)));
                }
            }
        }
        snap.cpu_physical_cores = physical_cores;
    }
    if let Ok(khz_str) =
        std::fs::read_to_string("/sys/devices/system/cpu/cpu0/cpufreq/cpuinfo_max_freq")
        && let Ok(khz) = khz_str.trim().parse::<f64>()
    {
        snap.cpu_max_mhz = Some(khz / 1000.0);
    }
    if let Ok(meminfo) = std::fs::read_to_string("/proc/meminfo") {
        for line in meminfo.lines() {
            if let Some(rest) = line.strip_prefix("MemTotal:") {
                let kb: Option<f64> = rest.split_whitespace().next().and_then(|s| s.parse().ok());
                if let Some(kb_val) = kb {
                    snap.system_ram_total_mb = Some(kb_val / 1024.0);
                }
                break;
            }
        }
    }
}

#[cfg(target_os = "macos")]
fn probe_macos_topology(_snap: &mut HardwareSnapshot) {
    // Subprocess-free: cpu_logical_threads is already populated via available_parallelism();
    // unexposed fields report N/A without spawning sysctl.
}

fn probe_cuda_static(snap: &mut HardwareSnapshot) {
    for cap in compute_backend::discover_all_capabilities() {
        if cap.backend == compute_backend::BackendKind::Cuda {
            snap.gpu_name = Some(cap.device_name.clone());
            if let Some(sms_part) = cap.device_name.split(" SMs)").next()
                && let Some(num_str) = sms_part.rsplit(' ').next()
                && let Ok(sms) = num_str.parse::<u32>()
            {
                snap.gpu_cores_or_sms = Some(sms);
            }
            break;
        }
    }
}

/// Return peak resident/working-set memory in bytes for the current process using OS APIs.
pub fn current_peak_process_ram_bytes() -> Option<u64> {
    compute_backend::current_peak_process_ram_bytes()
}

fn sample_process_ram_mb(_pid: u32) -> Option<f64> {
    current_peak_process_ram_bytes().map(|b| b as f64 / (1024.0 * 1024.0))
}

fn sample_system_ram_used_mb(_total_mb: Option<f64>) -> Option<f64> {
    compute_backend::current_system_ram_used_mb()
}

fn sample_cpu_current_mhz(fallback_max: Option<f64>) -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        if let Ok(khz_str) =
            std::fs::read_to_string("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
            && let Ok(khz) = khz_str.trim().parse::<f64>()
        {
            return Some(khz / 1000.0);
        }
        fallback_max
    }
    #[cfg(not(target_os = "linux"))]
    {
        fallback_max
    }
}

fn read_linux_rapl_energy_uj() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        let s = std::fs::read_to_string("/sys/class/powercap/intel-rapl:0/energy_uj").ok()?;
        s.trim().parse::<u64>().ok()
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

#[cfg(target_os = "windows")]
fn estimate_cpu_tdp_watts(cpu_model: Option<&str>, physical_cores: Option<u32>) -> f64 {
    if let Some(model) = cpu_model {
        let up = model.to_ascii_uppercase();
        if up.contains("HX") {
            return 55.0;
        }
        if up.contains("HS")
            || up.contains("5600H")
            || up.contains("5800H")
            || up.contains("6800H")
            || up.contains("12500H")
            || up.contains("12700H")
            || up.contains("13700H")
            || up.contains("14700H")
            || up.contains("H ")
            || up.ends_with('H')
        {
            return 45.0;
        }
        if up.contains('U') && (up.contains("RYZEN") || up.contains("CORE")) {
            return 15.0;
        }
        if up.contains('P') && up.contains("CORE") {
            return 28.0;
        }
        if up.contains("X3D") || up.contains('K') || up.contains("KF") {
            return 125.0;
        }
    }
    physical_cores
        .map(|c| (c as f64 * 7.5).clamp(15.0, 170.0))
        .unwrap_or(45.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slow_in_flight_probe_does_not_delay_finalize_over_50ms() {
        let count = Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let count_hook = Arc::clone(&count);
        let hook: Arc<dyn Fn() + Send + Sync> = Arc::new(move || {
            let n = count_hook.fetch_add(1, Ordering::SeqCst);
            if n >= 1 {
                thread::sleep(Duration::from_secs(4));
            }
        });
        let handle = spawn_job_telemetry_sampler_inner(
            99,
            "slow_probe_test".to_string(),
            "OpenQC".to_string(),
            "CpuReference".to_string(),
            Some(std::process::id()),
            Some(1),
            Some(hook),
        );
        // Wait long enough for sample 1 to complete and sample 2's 4-second probe to be in-flight
        thread::sleep(Duration::from_millis(550));
        let t0 = Instant::now();
        let completed =
            finalize_telemetry_now(&handle, "Completed", 0.55, Some(std::process::id()));
        let finalize_elapsed = t0.elapsed();
        assert!(
            finalize_elapsed < Duration::from_millis(50),
            "finalize_telemetry_now took {:?} (>= 50 ms) with in-flight slow probe",
            finalize_elapsed
        );
        assert!(
            completed.report.sample_count >= 1,
            "expected at least 1 collected sample before slow probe"
        );
    }

    #[test]
    fn formats_civil_utc_timestamps_and_benchmark_report() {
        let epoch = UNIX_EPOCH + Duration::from_secs(1_765_100_000);
        let ts = format_system_time_utc(epoch);
        assert!(ts.ends_with(" UTC"));
        assert!(ts.starts_with("202"));

        let report = JobTelemetryReport {
            job_id: 7,
            job_name: "opt_ch4".to_string(),
            engine_id: "openqc".to_string(),
            backend: "CUDA".to_string(),
            status_label: "Completed".to_string(),
            requested_nproc: Some(12),
            start_time: epoch,
            end_time: epoch + Duration::from_secs(12),
            wall_secs: 12.345,
            hardware: HardwareSnapshot {
                cpu_model: Some("Test CPU".to_string()),
                cpu_physical_cores: Some(8),
                cpu_logical_threads: Some(16),
                cpu_max_mhz: Some(4200.0),
                gpu_name: Some("Test GPU".to_string()),
                gpu_cores_or_sms: Some(16),
                gpu_max_mhz: Some(2100.0),
                gpu_vram_total_mb: Some(8192.0),
                gpu_power_limit_w: Some(200.0),
                system_ram_total_mb: Some(32768.0),
                cpu_tdp_watts: None,
                has_windows_hwmon_power: false,
            },
            has_nvidia_telemetry: true,
            peak_cpu_mhz: Some(4180.0),
            avg_cpu_mhz: Some(3950.0),
            peak_process_ram_mb: Some(256.5),
            peak_system_ram_used_mb: None,
            cpu_peak_watts: None,
            cpu_avg_watts: None,
            cpu_energy_joules: None,
            cpu_power_is_estimated: false,
            peak_gpu_mhz: Some(1980.0),
            peak_gpu_vram_mb: Some(512.0),
            gpu_peak_watts: Some(140.0),
            gpu_avg_watts: Some(115.0),
            gpu_energy_joules: Some(1419.67),
            sample_count: 20,
        };
        let lines = format_report_lines(&report);
        let joined = lines.join("\n");
        assert!(joined.contains("OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT"));
        assert!(joined.contains("12.345 s"));
        assert!(joined.contains("Test CPU"));
        assert!(joined.contains("140.00 W"));
        assert!(joined.contains("N/A (OS sensor unexposed)"));
    }
}
