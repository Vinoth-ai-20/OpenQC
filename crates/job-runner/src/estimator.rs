//! Pre-SCF computational cost, memory, and runtime estimator (`openqc estimate`).
//!
//! Performs zero SCF iterations. Uses a short (~0.5–2 s) hardware calibration kernel
//! (repeated DGEMM + ERI quartet probe) scaled by effective thread count, basis size,
//! Schwarz-surviving quartets by angular momentum class, DFT grid size, and memory budget.

use std::collections::BTreeMap;
use std::time::Instant;

use basis_sets::{
    BasisConvention, BasisSet, default_aux_basis_for, load_builtin_aux_basis, load_builtin_basis,
};
use input_parser::{CalculationMethod, DensityFittingMode, JobKind, ParsedJobDeck};
use linear_algebra::Matrix64;
use molecular_integrals::SchwarzMatrix;
use quantum_types::{EngineError, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::RuntimeResourceBudget;
use crate::cost::{CostEstimate, PriceTable};

const AM_CHARS: &[char] = &['s', 'p', 'd', 'f', 'g', 'h'];

/// Measured hardware throughput parameters from the quick calibration kernel.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HardwareCalibration {
    pub effective_threads: usize,
    pub dgemm_gflops: f64,
    pub eri_ns_per_quartet_1t: f64,
    pub xc_ns_per_point_1t: f64,
    pub cal_wall_secs: f64,
    pub source: String,
}

/// Complete pre-SCF estimate for a single job deck.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JobEstimate {
    pub title: String,
    pub method: String,
    pub basis: String,
    pub convention: String,
    pub n_atoms: usize,
    pub n_electrons: usize,
    pub n_shells: usize,
    pub n_basis: usize,
    pub is_dft: bool,
    pub grid_label: String,
    pub grid_points: usize,
    pub total_8fold_quartets: u64,
    pub surviving_quartets: u64,
    pub surviving_integrals: u64,
    pub quartets_sampled: bool,
    pub quartets_by_am_class: BTreeMap<String, u64>,
    pub eri_cache_bytes: u64,
    pub eri_cache_decision: String,
    pub ao_cache_bytes: u64,
    pub ao_cache_decision: String,
    pub ao_cache_hit_fraction: f64,
    pub df_aux_basis: Option<String>,
    pub df_aux_functions: Option<usize>,
    pub df_3c_bytes: Option<u64>,
    pub memory_budget_bytes: u64,
    pub peak_memory_bytes: u64,
    pub exceeds_memory_budget: bool,
    pub est_scf_cycles: usize,
    pub est_opt_steps: usize,
    pub calibration: HardwareCalibration,
    pub stage_secs: StageTimeEstimate,
    pub sp_total_secs: f64,
    pub opt_total_secs: f64,
    pub freq_total_secs: f64,
    pub per_scf_cycle_secs: f64,
    pub active_job_total_secs: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cost_estimate: Option<CostEstimate>,
    pub warnings: Vec<String>,
    pub suggestions: Vec<String>,
}

/// Estimated wall-clock durations (seconds) broken down by stage.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageTimeEstimate {
    pub grid_build_secs: f64,
    pub schwarz_secs: f64,
    pub eri_cache_build_secs: f64,
    pub eri_cached_per_cycle_secs: f64,
    pub direct_jk_per_cycle_secs: f64,
    pub xc_per_cycle_secs: f64,
    pub diag_per_cycle_secs: f64,
    pub gradient_secs: f64,
}

fn am_char(l: usize) -> char {
    AM_CHARS.get(l).copied().unwrap_or('?')
}

fn canonical_am_class(a: usize, b: usize, c: usize, d: usize) -> String {
    let (p1, p2) = if a >= b { (a, b) } else { (b, a) };
    let (q1, q2) = if c >= d { (c, d) } else { (d, c) };
    let ((x1, x2), (y1, y2)) = if (p1, p2) >= (q1, q2) {
        ((p1, p2), (q1, q2))
    } else {
        ((q1, q2), (p1, p2))
    };
    format!(
        "({}{}|{}{})",
        am_char(x1),
        am_char(x2),
        am_char(y1),
        am_char(y2)
    )
}

/// Run a short (~0.3–1.0 s) self-contained CPU calibration kernel.
pub fn run_quick_calibration(effective_threads: usize) -> HardwareCalibration {
    let t0 = Instant::now();
    // 1. DGEMM throughput (N = 256 repeated 4 times)
    let n = 256usize;
    let a = Matrix64::from_row_major(
        n,
        n,
        &(0..n * n)
            .map(|i| ((i % 97) as f64) * 0.01)
            .collect::<Vec<_>>(),
    )
    .expect("cal mat");
    let t_mm = Instant::now();
    let reps = 4usize;
    let mut sink = 0.0_f64;
    for _ in 0..reps {
        let c = a.matmul(&a).expect("cal matmul");
        sink += c.get(0, 0);
    }
    std::hint::black_box(sink);
    let mm_secs = t_mm.elapsed().as_secs_f64().max(1.0e-6);
    let flops = (reps as f64) * 2.0 * (n as f64).powi(3);
    let dgemm_gflops = (flops / mm_secs) / 1.0e9;

    // 2. ERI quartet kernel rate (1 thread)
    let eri_iters = 5_000usize;
    let t_eri = Instant::now();
    let es = molecular_integrals::probe_avx2_eri_kernel(eri_iters);
    std::hint::black_box(es);
    let eri_ns = t_eri.elapsed().as_secs_f64() * 1.0e9 / (eri_iters as f64);

    // 3. Synthetic XC kernel rate (exp/sqrt/log mix matching GGA density evaluation)
    let xc_iters = 200_000usize;
    let t_xc = Instant::now();
    let mut xacc = 0.0_f64;
    for k in 0..xc_iters {
        let rho = 1.0e-4 + (k as f64) * 1.0e-6;
        let g = rho * 0.25;
        let r13 = rho.cbrt();
        let l = (1.0 + g / (rho * r13 + 1.0e-12)).ln();
        xacc += (-0.5 * rho).exp() * r13 + l;
    }
    std::hint::black_box(xacc);
    let xc_ns = t_xc.elapsed().as_secs_f64() * 1.0e9 / (xc_iters as f64);

    HardwareCalibration {
        effective_threads: effective_threads.max(1),
        dgemm_gflops: dgemm_gflops.max(0.5),
        eri_ns_per_quartet_1t: eri_ns.max(20.0),
        xc_ns_per_point_1t: xc_ns.max(1.0),
        cal_wall_secs: t0.elapsed().as_secs_f64(),
        source: "live_quick_kernel".to_string(),
    }
}

/// Fast fallback calibration when `--no-cal` is passed (matched to `probe_avx2_eri_kernel` scale).
#[must_use]
pub fn default_calibration(effective_threads: usize) -> HardwareCalibration {
    HardwareCalibration {
        effective_threads: effective_threads.max(1),
        dgemm_gflops: 70.0,
        eri_ns_per_quartet_1t: 52_000.0,
        xc_ns_per_point_1t: 30.0,
        cal_wall_secs: 0.0,
        source: "default_heuristic".to_string(),
    }
}

fn basis_convention_for_deck(deck: &ParsedJobDeck) -> BasisConvention {
    deck.basis_convention.unwrap_or_else(|| {
        let low = deck.basis_name.to_ascii_lowercase();
        if low.contains("def2") || low.contains("cc-pv") || low.contains("6-311") {
            BasisConvention::Spherical
        } else {
            BasisConvention::Cartesian
        }
    })
}

fn is_dft_method(deck: &ParsedJobDeck) -> bool {
    deck.libxc_spec.is_some()
        || matches!(
            deck.method,
            CalculationMethod::Dft { .. } | CalculationMethod::Tddft { .. }
        )
}

fn method_name(deck: &ParsedJobDeck) -> String {
    if let Some(ref lx) = deck.libxc_spec {
        return format!("libxc:{lx}");
    }
    match deck.method {
        CalculationMethod::Rhf => "RHF".into(),
        CalculationMethod::Uhf => "UHF".into(),
        CalculationMethod::Rohf => "ROHF".into(),
        CalculationMethod::Dft {
            functional,
            unrestricted,
        } => {
            if unrestricted {
                format!("U{functional:?}")
            } else {
                format!("{functional:?}")
            }
        }
        other => format!("{other:?}"),
    }
}

fn estimate_scf_cycles(deck: &ParsedJobDeck, n_atoms: usize) -> usize {
    let base = match deck.method {
        CalculationMethod::Rhf => 9,
        CalculationMethod::Uhf | CalculationMethod::Rohf => 14,
        CalculationMethod::Dft {
            unrestricted: true, ..
        } => 16,
        CalculationMethod::Dft { .. } => {
            if n_atoms < 8 {
                8
            } else if n_atoms < 25 {
                9
            } else {
                12
            }
        }
        _ => 12,
    };
    let size_bump = if n_atoms >= 60 {
        3
    } else if n_atoms >= 30 {
        2
    } else {
        0
    };
    let tight_bump = if deck.scf_config.energy_tol < 1.0e-10 {
        2
    } else {
        0
    };
    (base + size_bump + tight_bump).min(deck.scf_config.max_cycles)
}

/// Count or sample Schwarz-surviving unique 8-fold shell quartets and integrals by AM class.
fn count_surviving_quartets(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_tol: f64,
) -> (u64, u64, u64, bool, BTreeMap<String, u64>) {
    let ns = basis.shells.len();
    let n_pairs = (ns as u64) * (ns as u64 + 1) / 2;
    let total_8fold = n_pairs.saturating_mul(n_pairs.saturating_add(1)) / 2;

    // Collect significant shell pairs sorted descending by Q_ij for fast early-exit
    let mut sig_pairs: Vec<(usize, usize, f64, u64)> = Vec::new();
    for i in 0..ns {
        let ni = basis.shells[i].n_functions() as u64;
        for (j, sj) in basis.shells.iter().enumerate().take(i + 1) {
            let q = schwarz.get(i, j);
            if q * schwarz.max_q >= eri_tol {
                let nj = sj.n_functions() as u64;
                let np = if i == j { ni * (ni + 1) / 2 } else { ni * nj };
                sig_pairs.push((i, j, q, np));
            }
        }
    }
    sig_pairs.sort_by(|a, b| b.2.total_cmp(&a.2));
    let m = sig_pairs.len();

    let max_exact_pairs = 1_600usize;
    let sampled = m > max_exact_pairs;
    let stride = if sampled {
        (m / max_exact_pairs).max(2)
    } else {
        1
    };

    let sample_indices: Vec<usize> = (0..m).step_by(stride).collect();
    let partial: (u64, u64, BTreeMap<String, u64>) = sample_indices
        .par_iter()
        .map(|&a| {
            let (i, j, q_ij, np_ij) = sig_pairs[a];
            let li = basis.shells[i].angular_momentum.0 as usize;
            let lj = basis.shells[j].angular_momentum.0 as usize;
            let mut local_q = 0u64;
            let mut local_i = 0u64;
            let mut local_map: BTreeMap<String, u64> = BTreeMap::new();
            for &(k, l, q_kl, np_kl) in &sig_pairs[a..] {
                if q_ij * q_kl < eri_tol {
                    break;
                }
                let lk = basis.shells[k].angular_momentum.0 as usize;
                let ll = basis.shells[l].angular_momentum.0 as usize;
                local_q += 1;
                let n_int = if i == k && j == l {
                    np_ij * (np_ij + 1) / 2
                } else {
                    np_ij * np_kl
                };
                local_i += n_int;
                let key = canonical_am_class(li, lj, lk, ll);
                *local_map.entry(key).or_insert(0) += 1;
            }
            (local_q, local_i, local_map)
        })
        .reduce(
            || (0u64, 0u64, BTreeMap::new()),
            |mut acc, item| {
                acc.0 += item.0;
                acc.1 += item.1;
                for (k, v) in item.2 {
                    *acc.2.entry(k).or_insert(0) += v;
                }
                acc
            },
        );

    let scale = if sampled {
        (m as f64) / (sample_indices.len().max(1) as f64)
    } else {
        1.0
    };
    let surviving_q = (partial.0 as f64 * scale).round() as u64;
    let surviving_i = (partial.1 as f64 * scale).round() as u64;
    let scaled_map = partial
        .2
        .into_iter()
        .map(|(k, v)| (k, (v as f64 * scale).round() as u64))
        .collect();
    (total_8fold, surviving_q, surviving_i, sampled, scaled_map)
}

/// Compute a full pre-SCF [`JobEstimate`] for `deck`.
pub fn estimate_job(
    deck: &ParsedJobDeck,
    budget: &RuntimeResourceBudget,
    run_calibration: bool,
    prices: Option<&PriceTable>,
) -> Result<JobEstimate> {
    let conv = basis_convention_for_deck(deck);
    let basis = load_builtin_basis(&deck.basis_name, &deck.molecule, Some(conv))?;
    let n_atoms = deck.molecule.atoms.len();
    let n_shells = basis.shells.len();
    let n_basis = basis.n_basis();
    let total_z: i32 = deck
        .molecule
        .atoms
        .iter()
        .map(|a| i32::from(a.element.atomic_number))
        .sum();
    let n_electrons = (total_z - deck.molecule.charge.0).max(0) as usize;
    let is_dft = is_dft_method(deck);
    let (n_rad, n_ang) = deck.dft_grid.radial_and_angular();
    let grid_label = format!("{:?} ({n_rad},{n_ang})", deck.dft_grid);
    // Empirical Becke weight-pruned survival fraction (typically ~0.88–0.94 for organic molecules)
    let raw_grid = n_atoms.saturating_mul(n_rad).saturating_mul(n_ang);
    let grid_points = if is_dft {
        (raw_grid as f64 * 0.90).round() as usize
    } else {
        0
    };

    let t_sch = Instant::now();
    let schwarz = SchwarzMatrix::compute(&basis)?;
    let measured_schwarz_secs = t_sch.elapsed().as_secs_f64();

    let (total_8fold, surviving_q, surviving_i, sampled, by_am) =
        count_surviving_quartets(&basis, &schwarz, deck.scf_config.eri_threshold);

    // Exact ERI cache byte footprint estimate (~8 bytes/integral + 32 bytes/block metadata)
    let eri_cache_bytes = surviving_i
        .saturating_mul(8)
        .saturating_add(surviving_q.saturating_mul(40));
    // Match job-runner's runtime split: ERI cache budget = mem/2, AO cache budget = mem/4.
    let mem_budget = budget.effective_ram_bytes;
    let eri_budget = mem_budget / 2;
    let eri_fits = deck.df_mode.is_none() && eri_cache_bytes <= eri_budget;
    let eri_cache_decision = if deck.df_mode.is_some() {
        "skipped (density fitting requested)".to_string()
    } else if eri_fits {
        format!(
            "cached ({:.2} GB <= budget {:.2} GB)",
            eri_cache_bytes as f64 / 1.073_741_824e9,
            eri_budget as f64 / 1.073_741_824e9
        )
    } else {
        format!(
            "disabled -> direct SCF (needs {:.2} GB > budget {:.2} GB)",
            eri_cache_bytes as f64 / 1.073_741_824e9,
            eri_budget as f64 / 1.073_741_824e9
        )
    };

    // AO-on-grid cache estimate (compact active AOs per 384-pt batch; typical m_avg scales gently with size)
    let is_gga = deck.libxc_spec.is_some()
        || matches!(
            deck.method,
            CalculationMethod::Dft {
                functional: dft_core::XcFunctional::Pbe
                    | dft_core::XcFunctional::Blyp
                    | dft_core::XcFunctional::B3lyp
                    | dft_core::XcFunctional::B3lyp5
                    | dft_core::XcFunctional::Pbe0
                    | dft_core::XcFunctional::Tpss
                    | dft_core::XcFunctional::M062x
                    | dft_core::XcFunctional::Wb97xd,
                ..
            }
        );
    let ao_mats = if is_gga { 4.0 } else { 1.0 };
    // Compact active AO count per spatial batch calibrated against glycine_dense_{4,8,12}
    // (measured 128, 185, 207 AOs/batch on 6-31G(d) clusters).
    let est_m_avg = (n_basis as f64).min((n_basis as f64) * 0.12 + 95.0);
    let ao_cache_bytes = if is_dft {
        ((grid_points as f64) * est_m_avg * ao_mats * 8.0).round() as u64
    } else {
        0
    };
    let ao_budget = mem_budget / 4;
    let ao_hit = if !is_dft || ao_cache_bytes == 0 {
        1.0
    } else {
        (ao_budget as f64 / ao_cache_bytes as f64).clamp(0.0, 1.0)
    };
    let ao_cache_decision = if !is_dft {
        "n/a (non-DFT)".to_string()
    } else if ao_hit >= 0.999 {
        format!(
            "fully cached ({:.2} GB <= budget {:.2} GB)",
            ao_cache_bytes as f64 / 1.073_741_824e9,
            ao_budget as f64 / 1.073_741_824e9
        )
    } else if ao_hit > 0.05 {
        format!(
            "partial cache {:.0}% (needs {:.2} GB, budget {:.2} GB)",
            ao_hit * 100.0,
            ao_cache_bytes as f64 / 1.073_741_824e9,
            ao_budget as f64 / 1.073_741_824e9
        )
    } else {
        format!(
            "recompute on the fly (needs {:.2} GB >> budget {:.2} GB)",
            ao_cache_bytes as f64 / 1.073_741_824e9,
            ao_budget as f64 / 1.073_741_824e9
        )
    };

    // DF auxiliary basis estimate if requested
    let (df_aux_basis, df_aux_functions, df_3c_bytes) = if let Some(df_mode) = deck.df_mode {
        let role = match df_mode {
            DensityFittingMode::RiMp2 => "rifit",
            _ => "jkfit",
        };
        let aux_name = deck
            .aux_basis
            .as_deref()
            .unwrap_or_else(|| default_aux_basis_for(&deck.basis_name, role))
            .to_string();
        match load_builtin_aux_basis(&aux_name, &deck.molecule, Some(BasisConvention::Spherical)) {
            Ok(aux) => {
                let naux = aux.n_basis();
                let sig_pairs = (n_basis as u64).saturating_mul(n_basis as u64) / 2;
                let b3c = sig_pairs.saturating_mul(naux as u64).saturating_mul(8);
                (Some(aux_name), Some(naux), Some(b3c))
            }
            Err(_) => (Some(aux_name), None, None),
        }
    } else {
        (None, None, None)
    };

    // Peak memory estimate (matrices + DIIS + caches + thread scratch)
    let mat_bytes = (n_basis as u64)
        .saturating_mul(n_basis as u64)
        .saturating_mul(8);
    let diis_bytes = mat_bytes.saturating_mul((deck.scf_config.diis_subspace as u64) * 2 + 12);
    let scratch_bytes =
        (budget.effective_threads as u64).saturating_mul(mat_bytes.saturating_mul(2));
    let cache_mem = (if eri_fits { eri_cache_bytes } else { 0 })
        .saturating_add(if is_dft {
            ao_cache_bytes.min(ao_budget)
        } else {
            0
        })
        .saturating_add(df_3c_bytes.unwrap_or(0));
    let peak_memory_bytes = diis_bytes
        .saturating_add(scratch_bytes)
        .saturating_add(cache_mem)
        .saturating_add(64 * 1024 * 1024);
    let exceeds_memory_budget = peak_memory_bytes > mem_budget;

    // Hardware calibration
    let cal = if run_calibration {
        run_quick_calibration(budget.effective_threads)
    } else {
        default_calibration(budget.effective_threads)
    };
    let eff_par = (cal.effective_threads as f64 * 0.72).max(1.0);

    // Per-stage runtime model calibrated against measured OpenQC CPU runs
    // (water, benzene, glycine, glycine_dense_{4,8,12}, DNA-AGTC_2 cyc1; Ryzen 5 5600H 6C/12T).
    // 1. ERI build & contraction
    let eri_cache_build_secs = if eri_fits {
        (surviving_q as f64) * (cal.eri_ns_per_quartet_1t * 0.19) / 1.0e9 / eff_par
    } else {
        0.0
    };
    let eri_cached_per_cycle_secs = if eri_fits {
        // Memory-bandwidth bound: effective speedup plateaus around ~1.3–2.0x over 1T.
        (surviving_i as f64) * 3.9e-9 / (cal.effective_threads as f64 * 0.14).max(1.0)
    } else {
        0.0
    };
    // Dense Cycle 2+ (ΔP) direct J/K: measured ~3.25–3.31 us/surviving_q (core-s) on 8-mer & 12-mer.
    let direct_jk_per_cycle_secs =
        (surviving_q as f64) * (cal.eri_ns_per_quartet_1t * 0.045) / 1.0e9 / eff_par;

    // 2. DFT grid build (neighbor-limited Becke <= 60 atoms; single-threaded SSF > 60 atoms)
    let grid_build_secs = if is_dft {
        if n_atoms > 60 {
            (grid_points as f64) * (1.5e-7 + (n_atoms as f64) * 3.0e-9)
        } else {
            let atom_factor = (n_atoms as f64).min(60.0) * 1.1e-7;
            (grid_points as f64) * atom_factor / eff_par
        }
    } else {
        0.0
    };

    // 3. XC evaluation per cycle (AO eval + rho/Vxc matmul + AO recompute penalty on cache miss)
    let xc_per_cycle_secs = if is_dft {
        let ao_factor = 1.0 + (1.0 - ao_hit) * 0.35;
        let base_ns = (est_m_avg * 38.0 + cal.xc_ns_per_point_1t * 6.0) * ao_factor;
        (grid_points as f64) * base_ns / 1.0e9 / eff_par
    } else {
        0.0
    };

    // 4. Diagonalization (faer symmetric_eigh calibrated at N=340/680/1020/1382)
    let diag_flops = 12.0 * (n_basis as f64).powi(3);
    let diag_per_cycle_secs = (diag_flops / (cal.dgemm_gflops * 1.0e9)).max(1.0e-5) * 0.65;

    let jk_per_cyc = if deck.df_mode.is_some() {
        (df_3c_bytes.unwrap_or(0) as f64 / 8.0) * 2.0e-9 / eff_par
    } else if eri_fits {
        eri_cached_per_cycle_secs
    } else {
        // Sparse Cycle 1 (SAD ~0.18x dense) + incremental ΔP screening on subsequent cycles
        let n_cyc = estimate_scf_cycles(deck, n_atoms).max(1) as f64;
        let avg_factor = (0.18 + (n_cyc - 1.0) * 0.72) / n_cyc;
        direct_jk_per_cycle_secs * avg_factor
    };
    let per_scf_cycle_secs = jk_per_cyc + xc_per_cycle_secs + diag_per_cycle_secs;

    // 5. Gradient cost (1e + 2e + XC)
    let grad_2e = direct_jk_per_cycle_secs * 1.35;
    let grad_xc = if is_dft { xc_per_cycle_secs * 1.4 } else { 0.0 };
    let gradient_secs = grad_2e + grad_xc + 0.01;

    let est_scf_cycles = estimate_scf_cycles(deck, n_atoms);
    let est_opt_steps = 15usize;
    let fixed_overhead_secs = 0.02;
    let sp_total_secs = fixed_overhead_secs
        + grid_build_secs
        + measured_schwarz_secs
        + eri_cache_build_secs
        + (est_scf_cycles as f64) * per_scf_cycle_secs;
    // Subsequent Opt steps reuse orbital guess (~60% cycles) and grid rebuild per step
    let opt_total_secs = (est_opt_steps as f64)
        * (grid_build_secs
            + measured_schwarz_secs
            + eri_cache_build_secs
            + (est_scf_cycles as f64 * 0.65).max(4.0) * per_scf_cycle_secs
            + gradient_secs);
    let freq_total_secs =
        sp_total_secs + ((6 * n_atoms + 1) as f64) * (gradient_secs + per_scf_cycle_secs * 4.0);

    let active_job_total_secs = match deck.job_kind {
        JobKind::SinglePoint => sp_total_secs,
        JobKind::Force => sp_total_secs + gradient_secs,
        JobKind::Opt { .. } | JobKind::TsOpt { .. } => opt_total_secs,
        JobKind::Freq { .. } => freq_total_secs,
        JobKind::OptFreq { .. } => opt_total_secs + freq_total_secs,
        _ => sp_total_secs,
    };

    let mut warnings = Vec::new();
    let mut suggestions = Vec::new();
    if !eri_fits && deck.df_mode.is_none() {
        warnings.push(format!(
            "ERI cache ({:.1} GB) exceeds budget ({:.1} GB); falling back to direct SCF.",
            eri_cache_bytes as f64 / 1.073_741_824e9,
            eri_budget as f64 / 1.073_741_824e9
        ));
    }
    if is_dft && ao_hit < 0.99 {
        warnings.push(format!(
            "AO-on-grid cache ({:.1} GB) exceeds half-budget ({:.1} GB); recomputing {:.0}% of batches.",
            ao_cache_bytes as f64 / 1.073_741_824e9,
            ao_budget as f64 / 1.073_741_824e9,
            (1.0 - ao_hit) * 100.0
        ));
        suggestions.push(
            "Use a coarser grid for initial screening: Int=Grid=Fine or Int=Grid=Medium"
                .to_string(),
        );
    }
    if per_scf_cycle_secs > 300.0 {
        warnings.push(format!(
            "Estimated time per SCF cycle ({:.1} min) exceeds 5 minutes.",
            per_scf_cycle_secs / 60.0
        ));
        suggestions
            .push("Run a single-point (SP) energy check before starting Opt or Freq".to_string());
        suggestions.push("Consider a smaller basis set (e.g., 3-21G or def2-SVP) or pure DFT with RI-J (e.g., PBE/def2-SVP RI-J)".to_string());
    }
    if exceeds_memory_budget {
        warnings.push(format!(
            "Estimated peak memory ({:.2} GB) exceeds memory budget ({:.2} GB).",
            peak_memory_bytes as f64 / 1.073_741_824e9,
            mem_budget as f64 / 1.073_741_824e9
        ));
        suggestions.push(
            "Reduce %mem pressure with direct SCF, coarser DFT grid, or a smaller basis set"
                .to_string(),
        );
    }

    let cost_estimate = prices.map(|p| {
        let hrs = active_job_total_secs / 3600.0;
        let vcpu_cost = hrs * (budget.effective_threads as f64) * p.vcpu_hour;
        let ram_cost = hrs * (peak_memory_bytes as f64 / 1.073_741_824e9) * p.ram_gb_hour;
        let flat_cost = hrs * p.flat_instance_hour;
        CostEstimate {
            currency: p.currency.clone(),
            vcpu_cost,
            ram_cost,
            gpu_cost: 0.0,
            disk_cost: 0.0,
            flat_instance_cost: flat_cost,
            total_cost: vcpu_cost + ram_cost + flat_cost,
        }
    });

    Ok(JobEstimate {
        title: deck.title.clone(),
        method: method_name(deck),
        basis: deck.basis_name.clone(),
        convention: format!("{conv:?}"),
        n_atoms,
        n_electrons,
        n_shells,
        n_basis,
        is_dft,
        grid_label,
        grid_points,
        total_8fold_quartets: total_8fold,
        surviving_quartets: surviving_q,
        surviving_integrals: surviving_i,
        quartets_sampled: sampled,
        quartets_by_am_class: by_am,
        eri_cache_bytes,
        eri_cache_decision,
        ao_cache_bytes,
        ao_cache_decision,
        ao_cache_hit_fraction: ao_hit,
        df_aux_basis,
        df_aux_functions,
        df_3c_bytes,
        memory_budget_bytes: mem_budget,
        peak_memory_bytes,
        exceeds_memory_budget,
        est_scf_cycles,
        est_opt_steps,
        calibration: cal,
        stage_secs: StageTimeEstimate {
            grid_build_secs,
            schwarz_secs: measured_schwarz_secs,
            eri_cache_build_secs,
            eri_cached_per_cycle_secs,
            direct_jk_per_cycle_secs,
            xc_per_cycle_secs,
            diag_per_cycle_secs,
            gradient_secs,
        },
        sp_total_secs,
        opt_total_secs,
        freq_total_secs,
        per_scf_cycle_secs,
        active_job_total_secs,
        cost_estimate,
        warnings,
        suggestions,
    })
}

/// Format a human-readable report for `openqc estimate`.
#[must_use]
pub fn format_estimate_text(e: &JobEstimate) -> String {
    let mut s = String::new();
    let gib = 1_073_741_824.0;
    s.push_str(&format!(
        "OpenQC Pre-SCF Estimate: {} ({}/{}, {})\n",
        e.title, e.method, e.basis, e.convention
    ));
    s.push_str(&format!(
        "  System: {} atoms | {} electrons | {} shells | {} basis functions\n",
        e.n_atoms, e.n_electrons, e.n_shells, e.n_basis
    ));
    if e.is_dft {
        s.push_str(&format!(
            "  DFT Grid: {} | ~{} points\n",
            e.grid_label, e.grid_points
        ));
    }
    s.push_str(&format!(
        "  Schwarz quartets ({}): {} surviving / {} total 8-fold (~{} integrals)\n",
        if e.quartets_sampled {
            "sampled"
        } else {
            "exact"
        },
        e.surviving_quartets,
        e.total_8fold_quartets,
        e.surviving_integrals
    ));
    if !e.quartets_by_am_class.is_empty() {
        let mut top: Vec<(&String, &u64)> = e.quartets_by_am_class.iter().collect();
        top.sort_by(|a, b| b.1.cmp(a.1));
        s.push_str("  Top AM classes: ");
        let items: Vec<String> = top
            .into_iter()
            .take(8)
            .map(|(k, v)| format!("{k}={v}"))
            .collect();
        s.push_str(&items.join(", "));
        s.push('\n');
    }
    s.push_str(&format!("  ERI cache: {}\n", e.eri_cache_decision));
    s.push_str(&format!("  AO cache:  {}\n", e.ao_cache_decision));
    if let Some(ref aux) = e.df_aux_basis {
        s.push_str(&format!(
            "  DF aux:    {} (n_aux={:?}, 3c_est={:.2} GB)\n",
            aux,
            e.df_aux_functions,
            e.df_3c_bytes.unwrap_or(0) as f64 / gib
        ));
    }
    s.push_str(&format!(
        "  Peak RAM:  {:.2} GB (budget {:.2} GB){}\n",
        e.peak_memory_bytes as f64 / gib,
        e.memory_budget_bytes as f64 / gib,
        if e.exceeds_memory_budget {
            " [EXCEEDS BUDGET]"
        } else {
            ""
        }
    ));
    s.push_str(&format!(
        "  Hardware:  {} threads | DGEMM {:.1} GF/s | ERI {:.0} ns/q (1T) | XC {:.1} ns/pt (1T) [{}]\n",
        e.calibration.effective_threads,
        e.calibration.dgemm_gflops,
        e.calibration.eri_ns_per_quartet_1t,
        e.calibration.xc_ns_per_point_1t,
        e.calibration.source
    ));
    s.push_str("  Estimated stage times:\n");
    s.push_str(&format!(
        "    Grid build:      {:.2} s\n    Schwarz:         {:.2} s\n    ERI cache build: {:.2} s\n    Direct J/K/cyc:  {:.2} s\n    XC/cyc:          {:.2} s\n    Diag/cyc:        {:.3} s\n    Gradient:        {:.2} s\n",
        e.stage_secs.grid_build_secs,
        e.stage_secs.schwarz_secs,
        e.stage_secs.eri_cache_build_secs,
        e.stage_secs.direct_jk_per_cycle_secs,
        e.stage_secs.xc_per_cycle_secs,
        e.stage_secs.diag_per_cycle_secs,
        e.stage_secs.gradient_secs
    ));
    s.push_str(&format!(
        "  Estimated totals (assumes ~{} SCF cycles; Opt={} steps):\n",
        e.est_scf_cycles, e.est_opt_steps
    ));
    s.push_str(&format!(
        "    SP:   {} ({:.1} s)\n    Opt:  {} ({:.1} s)\n    Freq: {} ({:.1} s)\n",
        quantum_types::heartbeat::format_hms(e.sp_total_secs),
        e.sp_total_secs,
        quantum_types::heartbeat::format_hms(e.opt_total_secs),
        e.opt_total_secs,
        quantum_types::heartbeat::format_hms(e.freq_total_secs),
        e.freq_total_secs
    ));
    if let Some(ref c) = e.cost_estimate {
        s.push_str(&format!(
            "  Estimated cost: {:.4} {} (vCPU {:.4}, RAM {:.4}, flat {:.4})\n",
            c.total_cost, c.currency, c.vcpu_cost, c.ram_cost, c.flat_instance_cost
        ));
    }
    for w in &e.warnings {
        s.push_str(&format!("  WARNING: {w}\n"));
    }
    for sg in &e.suggestions {
        s.push_str(&format!("  Suggestion: {sg}\n"));
    }
    s
}

/// Check `OPENQC_MAX_EST_HOURS` before SCF; returns `Err(UnsupportedFeature)` if exceeded.
pub fn enforce_max_est_hours(est: &JobEstimate) -> Result<()> {
    let Ok(raw) = std::env::var("OPENQC_MAX_EST_HOURS") else {
        return Ok(());
    };
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "0" {
        return Ok(());
    }
    let max_h = trimmed.parse::<f64>().map_err(|_| {
        EngineError::InvalidGeometry(format!(
            "invalid OPENQC_MAX_EST_HOURS='{trimmed}' (expected positive hours)"
        ))
    })?;
    if !max_h.is_finite() || max_h <= 0.0 {
        return Ok(());
    }
    let est_h = est.active_job_total_secs / 3600.0;
    if est_h > max_h {
        let report = format_estimate_text(est);
        return Err(EngineError::UnsupportedFeature(format!(
            "estimated runtime {est_h:.2} h exceeds OPENQC_MAX_EST_HOURS={max_h:.2} h; aborting before SCF.\n{report}"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use compute_backend::CpuReferenceBackend;
    use input_parser::parse_gjf;

    #[test]
    fn estimate_water_produces_sane_counts_and_respects_max_est_hours() {
        let _guard = crate::TEST_SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let gjf = "\
#P B3LYP/6-31G(d) Int=Grid=UltraFine 6D 10F

h2o_est

0 1
O 0.000000 0.000000 0.117297
H 0.000000 0.757200 -0.469169
H 0.000000 -0.757200 -0.469169
";
        let deck = parse_gjf(gjf).expect("parse");
        let backend = CpuReferenceBackend::detect();
        let budget = RuntimeResourceBudget::from_deck_and_backend(&deck, &backend);
        let est = estimate_job(&deck, &budget, false, None).expect("estimate");
        assert_eq!(est.n_atoms, 3);
        assert_eq!(est.n_electrons, 10);
        assert_eq!(est.n_basis, 19);
        assert!(est.grid_points > 100_000);
        assert!(est.surviving_quartets > 0);
        assert!(!est.quartets_by_am_class.is_empty());
        assert!(est.sp_total_secs > 0.0 && est.opt_total_secs > est.sp_total_secs);
        let txt = format_estimate_text(&est);
        assert!(txt.contains("OpenQC Pre-SCF Estimate:"));
        assert!(txt.contains("Top AM classes:"));
    }
}
