//! Unified runtime CPU thread and RAM/VRAM memory budget (`%nprocshared`, `%mem`, SLURM, cgroup).

use std::env;
use std::fs;

use compute_backend::ComputeBackend;
use input_parser::ParsedJobDeck;
use quantum_types::{EngineError, Result};

/// Runtime compute resource budget shared across execution stages (and Phase B memory-bounded kernels).
#[derive(Debug, Clone)]
pub struct RuntimeResourceBudget {
    pub requested_nproc: Option<usize>,
    pub effective_threads: usize,
    pub requested_mem_bytes: Option<u64>,
    pub effective_ram_bytes: u64,
    pub effective_vram_bytes: Option<u64>,
}

impl RuntimeResourceBudget {
    /// Compute the effective thread count and memory budget from the input deck,
    /// SLURM environment variables, Linux cgroups, and backend capabilities.
    #[must_use]
    pub fn from_deck_and_backend(deck: &ParsedJobDeck, backend: &dyn ComputeBackend) -> Self {
        let host_threads = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        let requested_nproc = deck.link0.nproc_shared;
        let mut threads = requested_nproc.unwrap_or(host_threads).max(1);

        if let Some(slurm_cpus) = env_usize("SLURM_CPUS_PER_TASK") {
            threads = threads.min(slurm_cpus.max(1));
        }
        if let Some(cgroup_cpus) = read_cgroup_cpu_limit() {
            threads = threads.min(cgroup_cpus.max(1));
        }
        threads = threads.min(host_threads.max(1)).max(1);

        let requested_mem_bytes = deck
            .link0
            .memory_spec
            .as_deref()
            .and_then(parse_gaussian_mem_bytes);

        let mut ram_limit = requested_mem_bytes.unwrap_or(u64::MAX);
        if let Some(slurm_mb) = env_u64("SLURM_MEM_PER_NODE") {
            ram_limit = ram_limit.min(slurm_mb.saturating_mul(1024 * 1024));
        } else if let Some(slurm_cpu_mb) = env_u64("SLURM_MEM_PER_CPU") {
            ram_limit = ram_limit.min(
                slurm_cpu_mb
                    .saturating_mul(threads as u64)
                    .saturating_mul(1024 * 1024),
            );
        }
        if let Some(cgroup_bytes) = read_cgroup_memory_limit() {
            ram_limit = ram_limit.min(cgroup_bytes);
        }
        if ram_limit == u64::MAX {
            // Safe fallback if neither %mem nor SLURM/cgroup limits are specified:
            // 50% of detected host RAM, or 2 GiB if host RAM could not be queried.
            let (host_mb, _) = compute_backend::host_ram_mb_and_physical_cores();
            ram_limit = match host_mb {
                Some(mb) if mb > 0.0 => ((mb * 1024.0 * 1024.0) * 0.5) as u64,
                _ => 2 * 1024 * 1024 * 1024,
            };
        }

        let effective_vram_bytes = backend
            .capabilities()
            .vram_bytes
            .map(|v| (v as f64 * 0.75) as u64);

        Self {
            requested_nproc,
            effective_threads: threads,
            requested_mem_bytes,
            effective_ram_bytes: ram_limit.max(64 * 1024 * 1024),
            effective_vram_bytes,
        }
    }

    /// Execute `f` inside a scoped `rayon` thread pool sized to `self.effective_threads`,
    /// reusing a process-wide cached pool per thread count.
    pub fn run_in_thread_pool<T: Send>(&self, f: impl FnOnce() -> Result<T> + Send) -> Result<T> {
        use std::collections::HashMap;
        use std::sync::{Arc, Mutex, OnceLock};
        static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
        let map = POOLS.get_or_init(|| Mutex::new(HashMap::new()));
        let pool = {
            let mut guard = map.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(existing) = guard.get(&self.effective_threads) {
                Arc::clone(existing)
            } else {
                let _setup = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::SetupAndBasis,
                );
                let built = Arc::new(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(self.effective_threads)
                        .build()
                        .map_err(|e| {
                            EngineError::Io(format!("failed to build rayon thread pool: {e}"))
                        })?,
                );
                guard.insert(self.effective_threads, Arc::clone(&built));
                built
            }
        };
        pool.install(f)
    }
}

/// Parse Gaussian `%mem` specifications (`16GB`, `4096MB`, `512MW`, `2000000KB`, `1024`).
#[must_use]
pub fn parse_gaussian_mem_bytes(spec: &str) -> Option<u64> {
    let s = spec.trim().to_ascii_uppercase();
    if s.is_empty() {
        return None;
    }
    let split_idx = s
        .find(|c: char| !c.is_ascii_digit() && c != '.')
        .unwrap_or(s.len());
    let num: f64 = s[..split_idx].trim().parse().ok()?;
    if !num.is_finite() || num <= 0.0 {
        return None;
    }
    let unit = s[split_idx..].trim();
    let mult: f64 = match unit {
        "" | "W" | "WORDS" => 8.0,
        "KW" => 8.0 * 1024.0,
        "MW" => 8.0 * 1024.0 * 1024.0,
        "GW" => 8.0 * 1024.0 * 1024.0 * 1024.0,
        "B" => 1.0,
        "KB" => 1024.0,
        "MB" => 1024.0 * 1024.0,
        "GB" => 1024.0 * 1024.0 * 1024.0,
        "TB" => 1024.0 * 1024.0 * 1024.0 * 1024.0,
        _ => return None,
    };
    Some((num * mult) as u64)
}

fn env_usize(key: &str) -> Option<usize> {
    env::var(key).ok()?.trim().parse::<usize>().ok()
}

fn env_u64(key: &str) -> Option<u64> {
    env::var(key).ok()?.trim().parse::<u64>().ok()
}

fn read_cgroup_cpu_limit() -> Option<usize> {
    // cgroup v2: "<quota> <period>"
    if let Ok(txt) = fs::read_to_string("/sys/fs/cgroup/cpu.max") {
        let mut parts = txt.split_whitespace();
        if let (Some(q_s), Some(p_s)) = (parts.next(), parts.next())
            && q_s != "max"
            && let (Ok(q), Ok(p)) = (q_s.parse::<f64>(), p_s.parse::<f64>())
            && p > 0.0
        {
            return Some((q / p).ceil().max(1.0) as usize);
        }
    }
    None
}

fn read_cgroup_memory_limit() -> Option<u64> {
    // cgroup v2
    if let Ok(txt) = fs::read_to_string("/sys/fs/cgroup/memory.max") {
        let t = txt.trim();
        if t != "max"
            && let Ok(v) = t.parse::<u64>()
        {
            return Some(v);
        }
    }
    // cgroup v1
    if let Ok(txt) = fs::read_to_string("/sys/fs/cgroup/memory/memory.limit_in_bytes")
        && let Ok(v) = txt.trim().parse::<u64>()
        && v < (1u64 << 60)
    {
        return Some(v);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_gaussian_mem_units_accurately() {
        assert_eq!(
            parse_gaussian_mem_bytes("16GB"),
            Some(16 * 1024 * 1024 * 1024)
        );
        assert_eq!(parse_gaussian_mem_bytes("512MB"), Some(512 * 1024 * 1024));
        assert_eq!(parse_gaussian_mem_bytes("100MW"), Some(800 * 1024 * 1024));
    }
}
