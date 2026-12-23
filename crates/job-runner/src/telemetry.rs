#![forbid(unsafe_code)]

use std::fs::OpenOptions;
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use serde_json::{Value, json};

#[derive(Debug, Clone, Default)]
pub struct HardwareSnapshot {
    pub cpu_model: Option<String>,
    pub cpu_physical_cores: Option<u32>,
    pub cpu_logical_threads: Option<u32>,
    pub cpu_max_mhz: Option<f64>,
    pub gpu_name: Option<String>,
    pub gpu_driver: Option<String>,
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
    pub gpu_used_by_job: bool,
    pub min_cpu_mhz: Option<f64>,
    pub peak_cpu_mhz: Option<f64>,
    pub avg_cpu_mhz: Option<f64>,
    pub cpu_core_secs: Option<f64>,
    pub avg_cores_busy: Option<f64>,
    pub cpu_efficiency: Option<f64>,
    pub peak_process_ram_mb: Option<f64>,
    pub ram_gb_hours: f64,
    pub peak_system_ram_used_mb: Option<f64>,
    pub disk_read_bytes: Option<u64>,
    pub disk_write_bytes: Option<u64>,
    pub cpu_peak_watts: Option<f64>,
    pub cpu_avg_watts: Option<f64>,
    pub cpu_energy_joules: Option<f64>,
    pub cpu_power_is_estimated: bool,
    pub peak_gpu_mhz: Option<f64>,
    pub peak_gpu_vram_mb: Option<f64>,
    pub gpu_util_avg_pct: Option<f64>,
    pub gpu_temp_peak_c: Option<f64>,
    pub gpu_peak_watts: Option<f64>,
    pub gpu_avg_watts: Option<f64>,
    pub gpu_energy_joules: Option<f64>,
    pub sample_count: usize,
}

#[derive(Debug, Clone, Default)]
struct TelemetrySamples {
    hardware: HardwareSnapshot,
    min_cpu_mhz: Option<f64>,
    cpu_mhz_sum: f64,
    cpu_mhz_cnt: usize,
    peak_cpu_mhz: Option<f64>,
    peak_process_ram_mb: Option<f64>,
    rss_mb_secs: f64,
    peak_system_ram_used_mb: Option<f64>,
    cpu_peak_watts: Option<f64>,
    cpu_watts_sum: f64,
    cpu_watts_cnt: usize,
    cpu_energy_joules: f64,
    cpu_power_is_estimated: bool,
    has_nvidia: bool,
    peak_gpu_mhz: Option<f64>,
    peak_gpu_vram_mb: Option<f64>,
    gpu_util_sum: f64,
    gpu_util_cnt: usize,
    gpu_temp_peak_c: Option<f64>,
    gpu_peak_watts: Option<f64>,
    gpu_watts_sum: f64,
    gpu_watts_cnt: usize,
    gpu_energy_joules: f64,
    gpu_energy_mj_start: Option<u64>,
    gpu_energy_mj_last: Option<u64>,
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
    pub start_instant: Instant,
    pub start_cpu_secs: Option<f64>,
    pub start_disk_read: Option<u64>,
    pub start_disk_write: Option<u64>,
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

fn telemetry_interval() -> Duration {
    let hz = std::env::var("OPENQC_TELEMETRY_HZ")
        .ok()
        .and_then(|s| s.trim().parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .map_or(1.0, |v| v.clamp(0.2, 5.0));
    Duration::from_secs_f64(1.0 / hz)
}

/// Spawns a low-overhead background sampler (`OPENQC_TELEMETRY_HZ`, default `1 Hz`) using direct
/// OS/driver APIs only (`crate::sysinfo`, dynamic NVML; never spawning subprocesses).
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
    let start_instant = Instant::now();
    let p0 = crate::sysinfo::sample_process();
    let (wake_tx, wake_rx) = mpsc::channel::<()>();
    let interval = telemetry_interval();

    let samples = Arc::new(Mutex::new(TelemetrySamples::default()));
    let samples_worker = Arc::clone(&samples);

    thread::spawn(move || {
        let cpu_info = crate::sysinfo::probe_cpu_static();
        let hardware = HardwareSnapshot {
            cpu_model: cpu_info.model,
            cpu_physical_cores: cpu_info.physical_cores,
            cpu_logical_threads: cpu_info.logical_threads,
            cpu_max_mhz: cpu_info.base_mhz,
            system_ram_total_mb: compute_backend::host_ram_mb_and_physical_cores().0,
            cpu_tdp_watts: cpu_info.tdp_watts,
            ..Default::default()
        };
        let nvml = crate::sysinfo::NvmlProbe::try_open();
        if !stop_worker.load(Ordering::Acquire)
            && let Ok(mut st) = samples_worker.lock()
        {
            st.hardware = hardware.clone();
            if let Some(ref probe) = nvml {
                let gs = probe.sample();
                st.has_nvidia = true;
                st.hardware.gpu_name = gs.name;
                st.hardware.gpu_driver = gs.driver_version;
                st.hardware.gpu_vram_total_mb = gs.vram_total_mb;
                st.gpu_energy_mj_start = gs.total_energy_mj;
                st.gpu_energy_mj_last = gs.total_energy_mj;
            }
        }
        let mut prev_rapl_uj = read_linux_rapl_energy_uj();
        let mut last_sample_time = Instant::now();

        loop {
            if stop_worker.load(Ordering::Acquire) {
                return;
            }
            let now = Instant::now();
            let dt_secs = now.duration_since(last_sample_time).as_secs_f64().max(0.01);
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

            let ps = crate::sysinfo::sample_process();
            let cur_rapl = read_linux_rapl_energy_uj();
            let gs_opt = nvml.as_ref().map(|p| p.sample());

            if !stop_worker.load(Ordering::Acquire)
                && let Ok(mut st) = samples_worker.lock()
            {
                st.sample_count += 1;
                if let Some(mhz) = ps.cpu_cur_mhz {
                    st.min_cpu_mhz = Some(st.min_cpu_mhz.map_or(mhz, |m| m.min(mhz)));
                    st.peak_cpu_mhz = Some(st.peak_cpu_mhz.map_or(mhz, |m| m.max(mhz)));
                    st.cpu_mhz_sum += mhz;
                    st.cpu_mhz_cnt += 1;
                }
                if let Some(mb) = ps.peak_rss_mb.or(ps.rss_mb) {
                    st.peak_process_ram_mb = Some(st.peak_process_ram_mb.map_or(mb, |p| p.max(mb)));
                }
                if let Some(mb) = ps.rss_mb {
                    st.rss_mb_secs += mb * dt_secs;
                }
                if let Some(sys_used) = ps.sys_ram_used_mb {
                    st.peak_system_ram_used_mb = Some(
                        st.peak_system_ram_used_mb
                            .map_or(sys_used, |p| p.max(sys_used)),
                    );
                }
                if let (Some(prev), Some(cur)) = (prev_rapl_uj, cur_rapl)
                    && cur >= prev
                {
                    let dj = (cur - prev) as f64 * 1.0e-6;
                    let w = dj / dt_secs;
                    st.cpu_energy_joules += dj;
                    st.cpu_watts_sum += w;
                    st.cpu_watts_cnt += 1;
                    st.cpu_peak_watts = Some(st.cpu_peak_watts.map_or(w, |p| p.max(w)));
                    st.cpu_power_is_estimated = false;
                    prev_rapl_uj = Some(cur);
                }
                if let Some(gs) = gs_opt {
                    st.has_nvidia = true;
                    if let Some(c) = gs.sm_clock_mhz {
                        st.peak_gpu_mhz = Some(st.peak_gpu_mhz.map_or(c, |p| p.max(c)));
                    }
                    if let Some(u) = gs.vram_used_mb {
                        st.peak_gpu_vram_mb = Some(st.peak_gpu_vram_mb.map_or(u, |p| p.max(u)));
                    }
                    if let Some(u) = gs.utilization_pct {
                        st.gpu_util_sum += u;
                        st.gpu_util_cnt += 1;
                    }
                    if let Some(t) = gs.temperature_c {
                        st.gpu_temp_peak_c = Some(st.gpu_temp_peak_c.map_or(t, |p| p.max(t)));
                    }
                    if let Some(w) = gs.power_watts {
                        st.gpu_watts_sum += w;
                        st.gpu_watts_cnt += 1;
                        st.gpu_peak_watts = Some(st.gpu_peak_watts.map_or(w, |p| p.max(w)));
                        st.gpu_energy_joules += w * dt_secs;
                    }
                    if let Some(mj) = gs.total_energy_mj {
                        if st.gpu_energy_mj_start.is_none() {
                            st.gpu_energy_mj_start = Some(mj);
                        }
                        st.gpu_energy_mj_last = Some(mj);
                    }
                }
            }

            if stop_worker.load(Ordering::Acquire) {
                return;
            }
            match wake_rx.recv_timeout(interval) {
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
        start_instant,
        start_cpu_secs: p0.cpu_time_secs,
        start_disk_read: p0.disk_read_bytes,
        start_disk_write: p0.disk_write_bytes,
        stop_flag,
        wake_tx,
        samples,
    }
}

/// Signal stop without waiting on any in-flight probe, take one inline final sample, and format.
pub fn finalize_telemetry_now(
    handle: &TelemetryHandle,
    status_label: &str,
    wall_secs: f64,
    _pid: Option<u32>,
) -> CompletedTelemetry {
    handle.stop_flag.store(true, Ordering::Release);
    let _ = handle.wake_tx.send(());

    let end_time = SystemTime::now();
    let wall_secs = wall_secs.max(0.001);
    let pf = crate::sysinfo::sample_process();

    let st = handle.samples.lock().map(|g| g.clone()).unwrap_or_default();

    let cpu_info = if st.hardware.cpu_model.is_some() {
        None
    } else {
        Some(crate::sysinfo::probe_cpu_static())
    };
    let mut hardware = st.hardware.clone();
    if let Some(ci) = cpu_info {
        hardware.cpu_model = ci.model;
        hardware.cpu_physical_cores = ci.physical_cores;
        hardware.cpu_logical_threads = ci.logical_threads;
        hardware.cpu_max_mhz = ci.base_mhz;
        hardware.cpu_tdp_watts = ci.tdp_watts;
        hardware.system_ram_total_mb = compute_backend::host_ram_mb_and_physical_cores().0;
    }

    let cpu_core_secs = match (handle.start_cpu_secs, pf.cpu_time_secs) {
        (Some(s), Some(e)) if e >= s => Some(e - s),
        _ => None,
    };
    let avg_cores_busy = cpu_core_secs.map(|cs| cs / wall_secs);
    let req_threads = handle
        .requested_nproc
        .or(hardware.cpu_logical_threads)
        .unwrap_or(1)
        .max(1) as f64;
    let cpu_efficiency = avg_cores_busy.map(|b| (b / req_threads).clamp(0.0, 2.0));

    let peak_process_ram_mb = match (st.peak_process_ram_mb, pf.peak_rss_mb.or(pf.rss_mb)) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (Some(a), None) => Some(a),
        (None, Some(b)) => Some(b),
        (None, None) => None,
    };
    let ram_gb_hours = if st.rss_mb_secs > 0.0 {
        (st.rss_mb_secs / 1024.0) / 3600.0
    } else if let Some(mb) = peak_process_ram_mb {
        (mb / 1024.0) * (wall_secs / 3600.0)
    } else {
        0.0
    };
    let disk_read_bytes = match (handle.start_disk_read, pf.disk_read_bytes) {
        (Some(s), Some(e)) if e >= s => Some(e - s),
        _ => None,
    };
    let disk_write_bytes = match (handle.start_disk_write, pf.disk_write_bytes) {
        (Some(s), Some(e)) if e >= s => Some(e - s),
        _ => None,
    };

    let (min_cpu_mhz, avg_cpu_mhz, peak_cpu_mhz) = if st.cpu_mhz_cnt > 0 {
        (
            st.min_cpu_mhz,
            Some(st.cpu_mhz_sum / st.cpu_mhz_cnt as f64),
            st.peak_cpu_mhz,
        )
    } else {
        (pf.cpu_cur_mhz, pf.cpu_cur_mhz, pf.cpu_cur_mhz)
    };

    // CPU power/energy: use RAPL when measured; else labeled ESTIMATE from TDP & utilization.
    let (cpu_avg_watts, cpu_peak_watts, cpu_energy_joules, cpu_power_is_estimated) =
        if st.cpu_watts_cnt > 0 {
            (
                Some(st.cpu_watts_sum / st.cpu_watts_cnt as f64),
                st.cpu_peak_watts,
                Some(st.cpu_energy_joules),
                false,
            )
        } else if let Some(tdp) = hardware.tdp_or_default() {
            let util = cpu_efficiency.unwrap_or(0.0).clamp(0.0, 1.0);
            let idle = tdp * 0.15;
            let avg_w = idle + (tdp - idle) * util;
            (Some(avg_w), Some(tdp), Some(avg_w * wall_secs), true)
        } else {
            (None, None, None, true)
        };

    let gpu_energy_joules = match (st.gpu_energy_mj_start, st.gpu_energy_mj_last) {
        (Some(s), Some(e)) if e > s => Some((e - s) as f64 / 1000.0),
        _ if st.gpu_watts_cnt > 0 => Some(st.gpu_energy_joules),
        _ => None,
    };
    let gpu_used_by_job = !handle.backend.eq_ignore_ascii_case("CpuReference")
        && !handle.backend.eq_ignore_ascii_case("cpu");

    let report = JobTelemetryReport {
        job_id: handle.job_id,
        job_name: handle.job_name.clone(),
        engine_id: handle.engine_id.clone(),
        backend: handle.backend.clone(),
        status_label: status_label.to_string(),
        requested_nproc: handle.requested_nproc,
        start_time: handle.start_time,
        end_time,
        wall_secs,
        hardware,
        has_nvidia_telemetry: st.has_nvidia,
        gpu_used_by_job,
        min_cpu_mhz,
        peak_cpu_mhz,
        avg_cpu_mhz,
        cpu_core_secs,
        avg_cores_busy,
        cpu_efficiency,
        peak_process_ram_mb,
        ram_gb_hours,
        peak_system_ram_used_mb: st.peak_system_ram_used_mb.or(pf.sys_ram_used_mb),
        disk_read_bytes,
        disk_write_bytes,
        cpu_peak_watts,
        cpu_avg_watts,
        cpu_energy_joules,
        cpu_power_is_estimated,
        peak_gpu_mhz: st.peak_gpu_mhz,
        peak_gpu_vram_mb: st.peak_gpu_vram_mb,
        gpu_util_avg_pct: if st.gpu_util_cnt > 0 {
            Some(st.gpu_util_sum / st.gpu_util_cnt as f64)
        } else {
            None
        },
        gpu_temp_peak_c: st.gpu_temp_peak_c,
        gpu_peak_watts: st.gpu_peak_watts,
        gpu_avg_watts: if st.gpu_watts_cnt > 0 {
            Some(st.gpu_watts_sum / st.gpu_watts_cnt as f64)
        } else {
            None
        },
        gpu_energy_joules,
        sample_count: st.sample_count,
    };
    let lines = format_report_lines(&report);
    CompletedTelemetry {
        job_id: handle.job_id,
        report,
        lines,
    }
}

impl HardwareSnapshot {
    fn tdp_or_default(&self) -> Option<f64> {
        self.cpu_tdp_watts
    }
}

pub fn format_report_lines(r: &JobTelemetryReport) -> Vec<String> {
    let hw = &r.hardware;
    let wall_h = r.wall_secs / 3600.0;
    let req_vcpu = r
        .requested_nproc
        .or(hw.cpu_logical_threads)
        .unwrap_or(1)
        .max(1);
    let vcpu_h_billed = wall_h * req_vcpu as f64;
    let core_h_used = r.cpu_core_secs.unwrap_or(0.0) / 3600.0;
    let peak_ram_gb = r.peak_process_ram_mb.unwrap_or(0.0) / 1024.0;
    let gpu_h = if r.gpu_used_by_job { wall_h } else { 0.0 };
    let disk_r_gb = r.disk_read_bytes.unwrap_or(0) as f64 / (1024.0 * 1024.0 * 1024.0);
    let disk_w_gb = r.disk_write_bytes.unwrap_or(0) as f64 / (1024.0 * 1024.0 * 1024.0);

    let fmt_opt_f = |v: Option<f64>, unit: &str, reason: &str| {
        v.map_or_else(|| format!("n/a ({reason})"), |x| format!("{x:.2} {unit}"))
    };
    let fmt_mhz =
        |v: Option<f64>| v.map_or_else(|| "n/a (OS sensor)".to_string(), |x| format!("{x:.0} MHz"));
    let gpu_tag = if r.gpu_used_by_job {
        ""
    } else {
        " [device-wide; not used by this job]"
    };
    let cpu_pwr_tag = if r.cpu_power_is_estimated {
        "ESTIMATED"
    } else {
        "MEASURED (RAPL)"
    };

    let mut lines = vec![
        "==============================================================================".into(),
        " OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT".into(),
        "==============================================================================".into(),
        " [JOB]".into(),
        format!(
            "   Job: {} | Status: {} | Engine: {} | Backend: {}",
            r.job_name, r.status_label, r.engine_id, r.backend
        ),
        format!(
            "   Requested vCPUs: {} | Samples: {}",
            req_vcpu, r.sample_count
        ),
        " [TIME]".into(),
        format!(
            "   Wall time: {:.3} s ({:.6} h) | Start: {} | End: {}",
            r.wall_secs,
            wall_h,
            fmt_epoch(r.start_time),
            fmt_epoch(r.end_time)
        ),
        " [CPU]".into(),
        format!(
            "   Model: {}",
            hw.cpu_model
                .as_deref()
                .unwrap_or("n/a (OS info unavailable)")
        ),
        format!(
            "   Cores: {} phys / {} log | Freq current min/avg/peak: {} / {} / {} | base: {}",
            hw.cpu_physical_cores
                .map_or_else(|| "n/a".into(), |c| c.to_string()),
            hw.cpu_logical_threads
                .map_or_else(|| "n/a".into(), |c| c.to_string()),
            fmt_mhz(r.min_cpu_mhz),
            fmt_mhz(r.avg_cpu_mhz),
            fmt_mhz(r.peak_cpu_mhz),
            fmt_mhz(hw.cpu_max_mhz)
        ),
        format!(
            "   CPU time: {} | Avg cores busy: {} | Efficiency: {}",
            fmt_opt_f(r.cpu_core_secs, "core-s", "OS timer"),
            fmt_opt_f(r.avg_cores_busy, "cores", "OS timer"),
            r.cpu_efficiency
                .map_or_else(|| "n/a (OS timer)".into(), |e| format!("{:.1}%", e * 100.0))
        ),
        " [MEMORY]".into(),
        format!(
            "   Peak process RSS: {} | System RAM: {} | RAM GB-h: {:.6}",
            fmt_opt_f(r.peak_process_ram_mb, "MB", "OS API"),
            fmt_opt_f(hw.system_ram_total_mb, "MB", "OS API"),
            r.ram_gb_hours
        ),
        " [DISK]".into(),
        format!(
            "   Process I/O read: {:.4} GB ({} B) | written: {:.4} GB ({} B)",
            disk_r_gb,
            r.disk_read_bytes.unwrap_or(0),
            disk_w_gb,
            r.disk_write_bytes.unwrap_or(0)
        ),
        format!(" [GPU]{gpu_tag}"),
    ];
    if r.has_nvidia_telemetry {
        lines.push(format!(
            "   Device: {} (driver {}) | VRAM used/total: {} / {}",
            hw.gpu_name.as_deref().unwrap_or("n/a"),
            hw.gpu_driver.as_deref().unwrap_or("n/a"),
            fmt_opt_f(r.peak_gpu_vram_mb, "MB", "NVML"),
            fmt_opt_f(hw.gpu_vram_total_mb, "MB", "NVML")
        ));
        lines.push(format!(
            "   SM clock peak: {} | Util avg: {} | Temp peak: {}",
            fmt_mhz(r.peak_gpu_mhz),
            fmt_opt_f(r.gpu_util_avg_pct, "%", "NVML"),
            fmt_opt_f(r.gpu_temp_peak_c, "C", "NVML")
        ));
    } else {
        lines.push("   Device: n/a (NVML unavailable)".into());
    }
    lines.push(" [ENERGY]".into());
    lines.push(format!(
        "   CPU power avg/peak ({cpu_pwr_tag}): {} / {} | Energy: {}",
        fmt_opt_f(r.cpu_avg_watts, "W", "sensor"),
        fmt_opt_f(r.cpu_peak_watts, "W", "sensor"),
        fmt_opt_f(r.cpu_energy_joules, "J", "sensor")
    ));
    lines.push(format!(
        "   GPU power avg/peak (NVML): {} / {} | Energy: {}",
        fmt_opt_f(r.gpu_avg_watts, "W", "NVML"),
        fmt_opt_f(r.gpu_peak_watts, "W", "NVML"),
        fmt_opt_f(r.gpu_energy_joules, "J", "NVML")
    ));
    lines.push(" [COST BASIS]".into());
    lines.push(format!(
        "   wall_h={wall_h:.6} | req_vcpu={req_vcpu} | core_h_used={core_h_used:.6} | vcpu_h_billed={vcpu_h_billed:.6}"
    ));
    lines.push(format!(
        "   peak_ram_gb={peak_ram_gb:.4} | ram_gb_h={:.6} | gpu_h={gpu_h:.6} | disk_gb_r={disk_r_gb:.4} | disk_gb_w={disk_w_gb:.4}",
        r.ram_gb_hours
    ));
    lines.push(
        "==============================================================================".into(),
    );
    lines
}

/// Serialize telemetry report to `<job>.telemetry.json` (`schema_version: 1`).
pub fn telemetry_to_json(r: &JobTelemetryReport) -> Value {
    let wall_h = r.wall_secs / 3600.0;
    let req_vcpu = r
        .requested_nproc
        .or(r.hardware.cpu_logical_threads)
        .unwrap_or(1)
        .max(1);
    json!({
        "schema_version": 1,
        "job": {
            "id": r.job_id,
            "name": r.job_name,
            "engine_id": r.engine_id,
            "backend": r.backend,
            "status": r.status_label,
            "requested_nproc": req_vcpu,
        },
        "time": {
            "wall_secs": r.wall_secs,
            "wall_hours": wall_h,
            "samples": r.sample_count,
        },
        "cpu": {
            "model": r.hardware.cpu_model,
            "physical_cores": r.hardware.cpu_physical_cores,
            "logical_threads": r.hardware.cpu_logical_threads,
            "min_mhz": r.min_cpu_mhz,
            "avg_mhz": r.avg_cpu_mhz,
            "peak_mhz": r.peak_cpu_mhz,
            "core_secs": r.cpu_core_secs,
            "avg_cores_busy": r.avg_cores_busy,
            "efficiency": r.cpu_efficiency,
        },
        "memory": {
            "peak_process_ram_mb": r.peak_process_ram_mb,
            "system_ram_total_mb": r.hardware.system_ram_total_mb,
            "peak_system_ram_used_mb": r.peak_system_ram_used_mb,
            "ram_gb_hours": r.ram_gb_hours,
        },
        "disk": {
            "read_bytes": r.disk_read_bytes,
            "write_bytes": r.disk_write_bytes,
        },
        "gpu": {
            "nvml_available": r.has_nvidia_telemetry,
            "used_by_job": r.gpu_used_by_job,
            "name": r.hardware.gpu_name,
            "driver": r.hardware.gpu_driver,
            "vram_total_mb": r.hardware.gpu_vram_total_mb,
            "peak_vram_used_mb": r.peak_gpu_vram_mb,
            "peak_sm_clock_mhz": r.peak_gpu_mhz,
            "avg_util_pct": r.gpu_util_avg_pct,
            "peak_temp_c": r.gpu_temp_peak_c,
        },
        "energy": {
            "cpu_power_source": if r.cpu_power_is_estimated { "ESTIMATED" } else { "RAPL" },
            "cpu_avg_watts": r.cpu_avg_watts,
            "cpu_peak_watts": r.cpu_peak_watts,
            "cpu_energy_joules": r.cpu_energy_joules,
            "gpu_avg_watts": r.gpu_avg_watts,
            "gpu_peak_watts": r.gpu_peak_watts,
            "gpu_energy_joules": r.gpu_energy_joules,
        },
        "cost_basis": {
            "wall_hours": wall_h,
            "requested_vcpus": req_vcpu,
            "cpu_core_hours_used": r.cpu_core_secs.unwrap_or(0.0) / 3600.0,
            "vcpu_hours_billed": wall_h * req_vcpu as f64,
            "peak_ram_gb": r.peak_process_ram_mb.unwrap_or(0.0) / 1024.0,
            "ram_gb_hours": r.ram_gb_hours,
            "gpu_hours": if r.gpu_used_by_job { wall_h } else { 0.0 },
            "disk_gb_read": r.disk_read_bytes.unwrap_or(0) as f64 / (1024.0 * 1024.0 * 1024.0),
            "disk_gb_written": r.disk_write_bytes.unwrap_or(0) as f64 / (1024.0 * 1024.0 * 1024.0),
        }
    })
}

pub fn append_lines_to_log(path: &Path, lines: &[String]) {
    if let Ok(mut f) = OpenOptions::new().create(true).append(true).open(path) {
        for line in lines {
            let _ = writeln!(f, "{line}");
        }
    }
}

pub fn current_peak_process_ram_bytes() -> Option<u64> {
    compute_backend::current_peak_process_ram_bytes()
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

fn fmt_epoch(t: SystemTime) -> String {
    let total_secs = t.duration_since(UNIX_EPOCH).unwrap_or_default().as_secs() as i64;
    let days = total_secs.div_euclid(86_400);
    let secs_of_day = total_secs.rem_euclid(86_400);
    let hour = secs_of_day / 3600;
    let minute = (secs_of_day % 3600) / 60;
    let second = secs_of_day % 60;
    // Howard Hinnant civil-from-days algorithm (proleptic Gregorian calendar, UTC).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if m <= 2 { y + 1 } else { y };
    format!("{year:04}-{m:02}-{d:02} {hour:02}:{minute:02}:{second:02} UTC")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slow_in_flight_probe_does_not_delay_finalize_over_50ms() {
        let slow = Arc::new(|| thread::sleep(Duration::from_secs(4)));
        let handle = spawn_job_telemetry_sampler_inner(
            99,
            "slow-probe-test".into(),
            "openqc-test".into(),
            "CpuReference".into(),
            Some(std::process::id()),
            Some(2),
            Some(slow),
        );
        thread::sleep(Duration::from_millis(80));
        let t0 = Instant::now();
        let done = finalize_telemetry_now(&handle, "Completed", 0.08, Some(std::process::id()));
        let elapsed = t0.elapsed();
        assert!(
            elapsed < Duration::from_millis(50),
            "finalize blocked for {elapsed:?} (>= 50ms)"
        );
        assert!(done.lines.iter().any(|l| l.contains("[COST BASIS]")));
        let js = telemetry_to_json(&done.report);
        assert_eq!(js["schema_version"], 1);
    }

    #[test]
    fn telemetry_sample_is_fast_and_has_no_command_new() {
        let t0 = Instant::now();
        let _ = crate::sysinfo::sample_process();
        let elapsed = t0.elapsed();
        assert!(
            elapsed < Duration::from_millis(50),
            "sample_process took {elapsed:?}"
        );
        let needle = concat!("Command", "::", "new");
        let src_tel = include_str!("telemetry.rs");
        let src_sys = include_str!("sysinfo/mod.rs");
        assert!(
            !src_tel.contains(needle),
            "telemetry.rs must not spawn subprocesses"
        );
        assert!(
            !src_sys.contains(needle),
            "sysinfo/mod.rs must not spawn subprocesses"
        );
    }
}
