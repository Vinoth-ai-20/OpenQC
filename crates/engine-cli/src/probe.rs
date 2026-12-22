//! Hidden `--runtime-probe` diagnostic micro-benchmarks.
//!
//! Measures `exp`, `ln`, `cbrt`, `powf`, and `erf` latency on typical inputs,
//! subnormal inputs, interleaved with the active AVX2/FMA ERI kernel, plus a
//! 1M-point AO evaluation micro-kernel.

use std::hint::black_box;
use std::time::Instant;

use serde_json::{Value, json};

const LIBM_ITERS: usize = 200_000;
const AO_POINTS: usize = 1_000_000;

/// Abramowitz-Stegun 7.1.26 approximation (mirrors `dft_core::xc_meta::erf_approx`).
#[inline]
fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * ax);
    let y = 1.0
        - (((((1.061_405_429 * t - 1.453_152_027) * t) + 1.421_413_741) * t - 0.284_496_736) * t
            + 0.254_829_592)
            * t
            * (-ax * ax).exp();
    sign * y
}

fn time_loop<F: FnMut(usize) -> f64>(iters: usize, mut f: F) -> (f64, f64) {
    let t0 = Instant::now();
    let mut acc = 0.0_f64;
    for i in 0..iters {
        acc += f(i);
    }
    let elapsed_ns = t0.elapsed().as_nanos() as f64;
    black_box(acc);
    (elapsed_ns / (iters as f64), acc)
}

fn bench_libm_suite(subnormal: bool, interleave_eri: bool) -> Value {
    let (exp_ns, exp_acc) = time_loop(LIBM_ITERS, |i| {
        if interleave_eri && (i & 63) == 0 {
            let _ = black_box(molecular_integrals::probe_avx2_eri_kernel(1));
        }
        let x = if subnormal {
            -710.0 - ((i & 255) as f64) * 0.05
        } else {
            -0.5 - ((i & 1023) as f64) * 0.01
        };
        black_box(x).exp()
    });
    let (ln_ns, ln_acc) = time_loop(LIBM_ITERS, |i| {
        if interleave_eri && (i & 63) == 0 {
            let _ = black_box(molecular_integrals::probe_avx2_eri_kernel(1));
        }
        let x = if subnormal {
            f64::from_bits(0x0000_0000_0001_0000 + (i as u64 & 1023))
        } else {
            0.05 + ((i & 1023) as f64) * 0.005
        };
        black_box(x).ln()
    });
    let (cbrt_ns, cbrt_acc) = time_loop(LIBM_ITERS, |i| {
        if interleave_eri && (i & 63) == 0 {
            let _ = black_box(molecular_integrals::probe_avx2_eri_kernel(1));
        }
        let x = if subnormal {
            f64::from_bits(0x0000_0000_0001_0000 + (i as u64 & 1023))
        } else {
            0.01 + ((i & 1023) as f64) * 0.005
        };
        black_box(x).cbrt()
    });
    let (powf_ns, powf_acc) = time_loop(LIBM_ITERS, |i| {
        if interleave_eri && (i & 63) == 0 {
            let _ = black_box(molecular_integrals::probe_avx2_eri_kernel(1));
        }
        let x = if subnormal {
            1.0e-3 + ((i & 255) as f64) * 1.0e-5
        } else {
            0.05 + ((i & 1023) as f64) * 0.005
        };
        let p = if subnormal { 105.0 } else { 1.0 / 3.0 };
        black_box(x).powf(p)
    });
    let (erf_ns, erf_acc) = time_loop(LIBM_ITERS, |i| {
        if interleave_eri && (i & 63) == 0 {
            let _ = black_box(molecular_integrals::probe_avx2_eri_kernel(1));
        }
        let x = if subnormal {
            f64::from_bits(0x0000_0000_0001_0000 + (i as u64 & 1023))
        } else {
            0.01 + ((i & 1023) as f64) * 0.004
        };
        erf_approx(black_box(x))
    });
    json!({
        "iters": LIBM_ITERS,
        "exp_ns": exp_ns,
        "ln_ns": ln_ns,
        "cbrt_ns": cbrt_ns,
        "powf_ns": powf_ns,
        "erf_ns": erf_ns,
        "checksum": exp_acc + ln_acc + cbrt_acc + powf_acc + erf_acc,
    })
}

fn bench_ao_microkernel() -> Value {
    let alphas = [3.42525091_f64, 0.62391373, 0.16885540];
    let coeffs = [0.15432897_f64, 0.53532814, 0.44463454];
    let t0 = Instant::now();
    let mut sum_val = 0.0_f64;
    let mut sum_grad = 0.0_f64;
    let mut subnormal_exps = 0_u64;
    for i in 0..AO_POINTS {
        let u = ((i & 1023) as f64) * 0.015;
        let dx = u - 1.2;
        let dy = ((i >> 4) & 511) as f64 * 0.02 - 1.0;
        let dz = ((i >> 7) & 511) as f64 * 0.02 - 1.0;
        let r2 = dx * dx + dy * dy + dz * dz;
        let mut v = 0.0_f64;
        let mut gx = 0.0_f64;
        let mut gy = 0.0_f64;
        let mut gz = 0.0_f64;
        for (&a, &c) in alphas.iter().zip(coeffs.iter()) {
            let e = (-a * r2).exp();
            if e.is_subnormal() {
                subnormal_exps += 1;
            }
            if e < 1.0e-18 {
                continue;
            }
            let rad = c * e;
            let two_a = 2.0 * a;
            v += rad * dx * dy;
            gx += rad * (dy - two_a * dx * dx * dy);
            gy += rad * (dx - two_a * dy * dy * dx);
            gz += rad * (-two_a * dz * dx * dy);
        }
        sum_val += v;
        sum_grad += gx + gy + gz;
    }
    let elapsed_ns = t0.elapsed().as_nanos() as f64;
    black_box(sum_val + sum_grad);
    json!({
        "points": AO_POINTS,
        "elapsed_secs": elapsed_ns / 1.0e9,
        "ns_per_point": elapsed_ns / (AO_POINTS as f64),
        "subnormal_exps": subnormal_exps,
        "checksum": sum_val + sum_grad,
    })
}

fn detect_cpu_info() -> Value {
    #[cfg_attr(
        not(any(target_os = "linux", target_os = "windows")),
        allow(unused_mut)
    )]
    let mut model = String::new();
    #[cfg_attr(not(target_os = "linux"), allow(unused_mut))]
    let mut flags = Vec::<String>::new();
    #[cfg(target_os = "linux")]
    if let Ok(cpuinfo) = std::fs::read_to_string("/proc/cpuinfo") {
        for line in cpuinfo.lines() {
            if model.is_empty()
                && line.starts_with("model name")
                && let Some((_, v)) = line.split_once(':')
            {
                model = v.trim().to_string();
            } else if flags.is_empty()
                && line.starts_with("flags")
                && let Some((_, v)) = line.split_once(':')
            {
                flags = v.split_whitespace().map(str::to_string).collect();
            }
            if !model.is_empty() && !flags.is_empty() {
                break;
            }
        }
    }
    #[cfg(target_os = "windows")]
    if model.is_empty() {
        model = std::env::var("PROCESSOR_IDENTIFIER").unwrap_or_default();
    }
    let detected = {
        #[cfg_attr(not(target_arch = "x86_64"), allow(unused_mut))]
        let mut f: Vec<&'static str> = Vec::new();
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("sse4.2") {
                f.push("sse4.2");
            }
            if std::arch::is_x86_feature_detected!("avx2") {
                f.push("avx2");
            }
            if std::arch::is_x86_feature_detected!("fma") {
                f.push("fma");
            }
            if std::arch::is_x86_feature_detected!("avx512f") {
                f.push("avx512f");
            }
            if std::arch::is_x86_feature_detected!("avx512dq") {
                f.push("avx512dq");
            }
            if std::arch::is_x86_feature_detected!("avx512vl") {
                f.push("avx512vl");
            }
        }
        f
    };
    let libm_name = if cfg!(target_env = "gnu") {
        "glibc libm (via Rust std)"
    } else if cfg!(target_env = "msvc") {
        "UCRT libm (via Rust std)"
    } else if cfg!(target_os = "macos") {
        "libSystem libm (via Rust std)"
    } else {
        "platform libm (via Rust std)"
    };
    json!({
        "os": std::env::consts::OS,
        "arch": std::env::consts::ARCH,
        "cpu_model": model,
        "detected_features": detected,
        "cpuinfo_flags_sample": flags.into_iter().filter(|s| {
            matches!(
                s.as_str(),
                "sse4_2" | "avx" | "avx2" | "fma" | "avx512f" | "avx512dq" | "avx512vl" | "avx512bw"
            )
        }).collect::<Vec<_>>(),
        "libm": libm_name,
        "env_openqc_no_avx2": std::env::var("OPENQC_NO_AVX2").ok(),
        "env_openqc_ftz": std::env::var("OPENQC_FTZ").ok(),
        "env_openqc_rho_cutoff": std::env::var("OPENQC_RHO_CUTOFF").ok(),
    })
}

pub fn run_runtime_probe() {
    let report = json!({
        "cpu": detect_cpu_info(),
        "typical": bench_libm_suite(false, false),
        "subnormal": bench_libm_suite(true, false),
        "interleaved_eri_typical": bench_libm_suite(false, true),
        "interleaved_eri_subnormal": bench_libm_suite(true, true),
        "ao_microkernel_1m": bench_ao_microkernel(),
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
}
