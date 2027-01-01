//! Restricted Hartree-Fock (RHF) self-consistent field solver and property evaluation.

pub mod diis;
pub mod nbo;
pub mod nmr;
pub mod rohf;
pub mod sad;
pub mod uhf;

use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::BasisSet;
use compute_backend::ComputeBackend;
use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
use molecular_integrals::{
    DfIntegrals, OneElectronIntegrals, SchwarzMatrix, build_jk_direct,
    compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::AU_TO_DEBYE;
use quantum_types::{EngineError, ExternalPotential, Result, SpinKind};
use serde::{Deserialize, Serialize};

pub use nbo::{LewisBondRecord, NboAnalysisResult, NpaAtomPopulation, compute_nbo_analysis};
pub use nmr::{
    AtomShieldingTensor, DEFAULT_CPHF_MAG_TOL, NmrResult, PolarizabilityResult,
    apply_reference_shifts, compute_nmr_shielding, compute_nmr_shielding_giao,
    compute_nmr_shielding_giao_with_xc, compute_static_polarizability,
    reference_shieldings_by_symbol, tms_reference_molecule,
};
pub use rohf::{RohfConfig, RohfResult, run_rohf, run_rohf_with_ext};
pub use uhf::{UhfConfig, UhfResult, run_uhf, run_uhf_with_ext};

use crate::diis::DiisExtrapolator;
use crate::sad::build_sad_density;

/// Initial orbital/density guess method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum InitialGuess {
    /// Superposition of spherically averaged atomic densities (default; avoids core-guess excited traps).
    Sad,
    /// Diagonalize $H^{\text{core}} = T + V_{ne}$ in the orthonormalized basis.
    Core,
}

pub fn default_true() -> bool {
    true
}

/// Occupied MO coefficients from a previous geometry for overlap-projected orbital reuse.
#[derive(Debug, Clone)]
pub struct OrbitalReuseGuess {
    /// Occupied alpha (or closed-shell) MO coefficients (`n_basis x n_occ_a`).
    pub c_occ_alpha: Matrix64,
    /// Occupied beta MO coefficients (`n_basis x n_occ_b`), present for UHF/UKS.
    pub c_occ_beta: Option<Matrix64>,
}

/// Returns `false` when `OPENQC_GUESS_REUSE=0`, otherwise `true`.
#[inline]
pub fn guess_reuse_enabled() -> bool {
    std::env::var("OPENQC_GUESS_REUSE").ok().as_deref() != Some("0")
}

/// Extract the first `n_occ` occupied columns from a row-major `n_basis x n_indep` MO matrix.
pub fn extract_occupied_block(
    mo_row_major: &[f64],
    n_basis: usize,
    n_indep: usize,
    n_occ: usize,
) -> Matrix64 {
    let mut occ = Matrix64::zeros(n_basis, n_occ);
    for r in 0..n_basis {
        for c in 0..n_occ.min(n_indep) {
            occ.set(r, c, mo_row_major[r * n_indep + c]);
        }
    }
    occ
}

/// Orthonormalize occupied orbitals in a new overlap metric:
/// $C' = C_{\text{occ}} (C_{\text{occ}}^T S_{\text{new}} C_{\text{occ}})^{-1/2}$.
pub fn project_occupied_orbitals(
    c_occ: &Matrix64,
    s_new: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<Option<Matrix64>> {
    let n_basis = s_new.nrows();
    let n_occ = c_occ.ncols();
    if n_occ == 0 || c_occ.nrows() != n_basis || s_new.ncols() != n_basis {
        return Ok(None);
    }
    let sc = backend.matmul(s_new, c_occ)?;
    let m = backend.matmul(&c_occ.transpose(), &sc)?;
    let eig = backend.symmetric_eigh(&m)?;
    if eig
        .eigenvalues
        .iter()
        .any(|&v| !v.is_finite() || v <= 1.0e-10)
    {
        return Ok(None);
    }
    let mut scaled = Matrix64::zeros(n_occ, n_occ);
    for i in 0..n_occ {
        for j in 0..n_occ {
            let inv_sqrt = 1.0 / eig.eigenvalues[j].sqrt();
            scaled.set(i, j, eig.eigenvectors.get(i, j) * inv_sqrt);
        }
    }
    let m_inv_sqrt = backend.matmul(&scaled, &eig.eigenvectors.transpose())?;
    let c_prime = backend.matmul(c_occ, &m_inv_sqrt)?;
    Ok(Some(c_prime))
}

/// Configuration for a Restricted Hartree-Fock calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RhfConfig {
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub density_rms_tol: f64,
    /// Require `RMS(dP) < density_rms_tol` for convergence (default `true`; `false` for energy-only SP).
    #[serde(default = "default_true")]
    pub require_density_rms: bool,
    /// Optional maximum commutator error `max|[F,D]|` threshold.
    #[serde(default)]
    pub commutator_tol: Option<f64>,
    pub eri_threshold: f64,
    pub overlap_threshold: f64,
    pub diis_subspace: usize,
    pub damping_factor: Option<f64>,
    /// Optional fixed virtual-orbital level shift (Eh) that tapers to 0.0 near convergence.
    #[serde(default)]
    pub level_shift_ha: Option<f64>,
    /// Automatically engage temporary level-shifting + damping when SCF oscillates.
    #[serde(default = "default_true")]
    pub adaptive_stabilization: bool,
    pub guess: InitialGuess,
    /// Optional memory budget in bytes for the in-core ERI cache (`None` forces direct J/K).
    #[serde(default)]
    pub eri_cache_budget_bytes: Option<u64>,
    /// Optional occupied orbitals from a previous geometry for overlap-projected initial guess.
    #[serde(skip)]
    pub reuse_guess: Option<OrbitalReuseGuess>,
}

impl Default for RhfConfig {
    fn default() -> Self {
        Self {
            max_cycles: 128,
            energy_tol: 1.0e-8,
            density_rms_tol: 1.0e-8,
            require_density_rms: true,
            commutator_tol: None,
            eri_threshold: 1.0e-12,
            overlap_threshold: DEFAULT_OVERLAP_THRESHOLD,
            diis_subspace: 8,
            damping_factor: None,
            level_shift_ha: None,
            adaptive_stabilization: true,
            guess: InitialGuess::Sad,
            eri_cache_budget_bytes: None,
            reuse_guess: None,
        }
    }
}

/// Telemetry emitted after each SCF iteration.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScfCycleRecord {
    pub cycle: usize,
    pub electronic_energy_ha: f64,
    pub total_energy_ha: f64,
    pub delta_energy_ha: f64,
    pub rms_density_change: f64,
    pub max_diis_error: f64,
}

/// Complete converged RHF result including orbitals, density, energies, and properties.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RhfResult {
    pub spin_kind: SpinKind,
    pub n_electrons: usize,
    pub n_occ: usize,
    pub n_basis: usize,
    pub n_independent: usize,
    pub nuclear_repulsion_ha: f64,
    pub electronic_energy_ha: f64,
    pub total_energy_ha: f64,
    pub kinetic_energy_ha: f64,
    pub virial_ratio: f64,
    pub converged: bool,
    pub cycles: Vec<ScfCycleRecord>,
    pub orbital_energies_ha: Vec<f64>,
    /// Row-major MO coefficient matrix $C$ of shape $(N_{\text{basis}}, N_{\text{indep}})$.
    pub mo_coefficients: Vec<f64>,
    /// Row-major density matrix $P$ of shape $(N_{\text{basis}}, N_{\text{basis}})$.
    pub density_matrix: Vec<f64>,
    pub mulliken_charges: Vec<f64>,
    pub dipole_au: [f64; 3],
    pub dipole_debye: f64,
}

/// Execute Restricted Hartree-Fock SCF on a closed-shell molecule.
pub fn run_rhf<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &RhfConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<RhfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rhf_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute Restricted Hartree-Fock SCF with an optional external density-dependent potential (e.g., PCM).
pub fn run_rhf_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &RhfConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<RhfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rhf_with_ext_and_df(
        molecule, basis, backend, config, ext_pot, None, cancel, on_cycle,
    )
}

/// Execute Restricted Hartree-Fock SCF with optional external potential and optional DF/RI integrals (`RI-JK`).
#[allow(clippy::too_many_arguments)]
pub fn run_rhf_with_ext_and_df<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &RhfConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    df: Option<&DfIntegrals>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<RhfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    if n_alpha != n_beta {
        return Err(EngineError::UnsupportedFeature(format!(
            "RHF requires a closed-shell singlet (n_alpha={n_alpha} != n_beta={n_beta}); use UHF for open-shell systems"
        )));
    }
    let n_occ = n_alpha;
    let n_elec = 2 * n_occ;
    let n_basis = basis.n_basis();
    if n_occ > n_basis {
        return Err(EngineError::InvalidBasisSet {
            basis: basis.name.clone(),
            reason: format!(
                "basis has {n_basis} functions but requires >= {n_occ} occupied orbitals"
            ),
        });
    }

    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ortho = {
        let _s =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::SetupAndBasis);
        one_e
            .overlap
            .build_orthogonalizer(config.overlap_threshold)?
    };
    let n_indep = ortho.n_independent;
    let schwarz = SchwarzMatrix::compute(basis)?;
    let e_nn = molecule.nuclear_repulsion_energy();

    let eri_cache = if df.is_some() {
        None
    } else {
        molecular_integrals::try_build_eri_cache(
            basis,
            &schwarz,
            config.eri_threshold,
            None,
            config.eri_cache_budget_bytes,
        )?
    };

    let try_reuse = config.reuse_guess.is_some() && guess_reuse_enabled();
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    let mut orbital_energies = vec![0.0; n_indep];
    let mut mo_coeffs = Matrix64::zeros(n_basis, n_indep);
    let mut density = Matrix64::zeros(n_basis, n_basis);
    let mut cycles = Vec::with_capacity(config.max_cycles.min(32));
    let mut converged = false;
    let mut final_elec_energy = 0.0;

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                if let Some(c_prime) =
                    project_occupied_orbitals(&reuse.c_occ_alpha, &one_e.overlap, backend)?
                {
                    let d = build_closed_shell_density(&c_prime, c_prime.ncols(), backend)?;
                    Some((vec![0.0; n_indep], Matrix64::zeros(n_basis, n_indep), d))
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        if use_reuse && projected.is_none() {
            continue;
        }
        let used_projected = projected.is_some();
        (orbital_energies, mo_coeffs, density) = match projected {
            Some(p) => p,
            None => match config.guess {
                InitialGuess::Sad => {
                    let p_sad = build_sad_density(molecule, basis, backend)?;
                    (vec![0.0; n_indep], Matrix64::zeros(n_basis, n_indep), p_sad)
                }
                InitialGuess::Core => {
                    let (eps, c) = solve_roothaan(&one_e.core_hamiltonian, &ortho.x, backend)?;
                    let d = build_closed_shell_density(&c, n_occ, backend)?;
                    (eps, c, d)
                }
            },
        };

        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        let mut prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_elec_energy = 0.0;
        let mut diverged = false;
        let max_attempt_cycles = if use_reuse && config.max_cycles > 32 {
            32
        } else {
            config.max_cycles
        };

        for cycle in 1..=max_attempt_cycles {
            if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
                return Err(EngineError::Numerical(
                    "calculation cancelled by caller".into(),
                ));
            }
            quantum_types::stage_timers::inc_scf_cycles(1);

            let (j_mat, k_mat) = if let Some(df_int) = df {
                let _eri = quantum_types::stage_timers::parallel_scope(
                    quantum_types::stage_timers::Stage::EriJkBuild,
                );
                let j_df = df_int.compute_j(&density);
                let has_mo =
                    cycle > 1 || used_projected || matches!(config.guess, InitialGuess::Core);
                let k_df = if has_mo {
                    let mut c_occ = Matrix64::zeros(n_basis, n_occ);
                    for r in 0..n_basis {
                        for c in 0..n_occ {
                            c_occ.set(r, c, mo_coeffs.get(r, c));
                        }
                    }
                    let ka = df_int.compute_k_from_occ(&c_occ);
                    let mut k_tot = Matrix64::zeros(n_basis, n_basis);
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            k_tot.set(r, c, 2.0 * ka.get(r, c));
                        }
                    }
                    k_tot
                } else {
                    let (_, k_ex) =
                        build_jk_direct(basis, &schwarz, &density, config.eri_threshold)?;
                    k_ex
                };
                (j_df, k_df)
            } else if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &density)?
            } else {
                build_jk_direct(basis, &schwarz, &density, config.eri_threshold)?
            };
            let (fock_for_step, total_energy, elec_energy, delta_e, max_diis_err, active_shift) = {
                let _la = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DiisAndLinearAlgebra,
                );
                let fock_vac = build_rhf_fock(&one_e.core_hamiltonian, &j_mat, &k_mat);

                // E_elec(vac) = 0.5 * Tr(P * (H_core + F_vac)), then add external PCM interaction if present
                let h_plus_f = add_matrices(&one_e.core_hamiltonian, &fock_vac);
                let mut elec_energy = 0.5 * density.frobenius_dot(&h_plus_f)?;
                let fock = if let Some(ext) = ext_pot {
                    let p_vec = matrix_to_row_major(&density);
                    let (e_ext, v_ext) = ext.evaluate(&p_vec, n_basis)?;
                    elec_energy += e_ext;
                    add_matrices(
                        &fock_vac,
                        &Matrix64::from_row_major(n_basis, n_basis, &v_ext)?,
                    )
                } else {
                    fock_vac
                };
                let total_energy = elec_energy + e_nn;
                let delta_e = if cycle == 1 {
                    elec_energy
                } else {
                    total_energy - prev_energy
                };

                // DIIS commutator residual in orthonormal frame: X^T (F P S - S P F) X
                let fps = backend.matmul(&fock, &density)?.matmul(&one_e.overlap)?;
                let spf = fps.transpose();
                let err_ao = sub_matrices(&fps, &spf);
                let err_orth = ortho.x.transpose().matmul(&err_ao)?.matmul(&ortho.x)?;

                let (maybe_f_diis, max_diis_err) =
                    diis.push_and_extrapolate(fock.clone(), err_orth);
                let fock_for_step = maybe_f_diis.unwrap_or(fock);

                let active_shift = if let Some(s) = config.level_shift_ha {
                    if max_diis_err > 1.0e-3 { s } else { 0.0 }
                } else if config.adaptive_stabilization
                    && cycle > 6
                    && (delta_e > 1.0e-3 || (cycle > 10 && max_diis_err > 0.1))
                {
                    0.25
                } else {
                    0.0
                };
                (
                    fock_for_step,
                    total_energy,
                    elec_energy,
                    delta_e,
                    max_diis_err,
                    active_shift,
                )
            };

            let (new_eps, new_c) = if active_shift > 0.0 {
                let _diag = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::Diagonalization,
                );
                solve_roothaan_level_shifted(
                    &fock_for_step,
                    &mo_coeffs,
                    n_occ,
                    active_shift,
                    backend,
                )?
            } else {
                let f_orth = {
                    let _la = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::DiisAndLinearAlgebra,
                    );
                    let xt = ortho.x.transpose();
                    backend.matmul(&xt, &fock_for_step)?.matmul(&ortho.x)?
                };
                let eig = {
                    let _diag = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::Diagonalization,
                    );
                    backend.symmetric_eigh(&f_orth)?
                };
                let c = {
                    let _dens = quantum_types::stage_timers::scope(
                        quantum_types::stage_timers::Stage::DensityBuild,
                    );
                    backend.matmul(&ortho.x, &eig.eigenvectors)?
                };
                (eig.eigenvalues, c)
            };
            let mut new_density = {
                let _dens = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DensityBuild,
                );
                build_closed_shell_density(&new_c, n_occ, backend)?
            };
            let effective_damp = if let Some(damp) = config.damping_factor {
                Some(damp)
            } else if active_shift > 0.0 {
                Some(0.35)
            } else {
                None
            };
            if let Some(damp) = effective_damp
                && cycle > 1
                && (0.0..1.0).contains(&damp)
            {
                new_density = blend_matrices(&density, &new_density, damp);
            }

            let rms_dp = rms_difference(&new_density, &density);
            let rec = ScfCycleRecord {
                cycle,
                electronic_energy_ha: elec_energy,
                total_energy_ha: total_energy,
                delta_energy_ha: delta_e,
                rms_density_change: rms_dp,
                max_diis_error: max_diis_err,
            };
            on_cycle(&rec);
            cycles.push(rec);

            orbital_energies = new_eps;
            mo_coeffs = new_c;
            density = new_density;
            prev_energy = total_energy;
            final_elec_energy = elec_energy;

            let e_ok = delta_e.abs() < config.energy_tol;
            let d_ok = !config.require_density_rms || rms_dp < config.density_rms_tol;
            let c_ok = config.commutator_tol.is_none_or(|tol| max_diis_err < tol);
            if cycle > 1 && e_ok && d_ok && c_ok {
                converged = true;
                break;
            }
            if use_reuse
                && (!total_energy.is_finite() || ((2..=4).contains(&cycle) && delta_e > 0.25))
            {
                diverged = true;
                break;
            }
        }

        if use_reuse && (diverged || !converged) {
            continue;
        }
        break;
    }

    if !converged {
        return Err(EngineError::Numerical(format!(
            "RHF SCF failed to converge within {} cycles (last dE={:.3e}, rms_dP={:.3e})",
            config.max_cycles,
            cycles.last().map_or(f64::NAN, |c| c.delta_energy_ha),
            cycles.last().map_or(f64::NAN, |c| c.rms_density_change),
        )));
    }

    let (
        kinetic_energy_ha,
        total_energy_ha,
        virial_ratio,
        mulliken_charges,
        dipole_au,
        dipole_debye,
    ) = {
        let _post = quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::PostScf);
        let kinetic_energy_ha = density.frobenius_dot(&one_e.kinetic)?;
        let total_energy_ha = final_elec_energy + e_nn;
        let virial_ratio = -(total_energy_ha - kinetic_energy_ha) / kinetic_energy_ha;

        let mulliken_charges = compute_mulliken_charges(molecule, basis, &density, &one_e.overlap)?;
        let (dipole_au, dipole_debye) = compute_dipole(molecule, &density, &one_e)?;
        (
            kinetic_energy_ha,
            total_energy_ha,
            virial_ratio,
            mulliken_charges,
            dipole_au,
            dipole_debye,
        )
    };

    Ok(RhfResult {
        spin_kind: SpinKind::Restricted,
        n_electrons: n_elec,
        n_occ,
        n_basis,
        n_independent: n_indep,
        nuclear_repulsion_ha: e_nn,
        electronic_energy_ha: final_elec_energy,
        total_energy_ha,
        kinetic_energy_ha,
        virial_ratio,
        converged,
        cycles,
        orbital_energies_ha: orbital_energies,
        mo_coefficients: matrix_to_row_major(&mo_coeffs),
        density_matrix: matrix_to_row_major(&density),
        mulliken_charges,
        dipole_au,
        dipole_debye,
    })
}

fn solve_roothaan(
    fock: &Matrix64,
    x: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Matrix64)> {
    let f_orth = backend.matmul(&x.transpose(), fock)?.matmul(x)?;
    let eig = backend.symmetric_eigh(&f_orth)?;
    let c = backend.matmul(x, &eig.eigenvectors)?;
    Ok((eig.eigenvalues, c))
}

/// Level-shifted Roothaan step in the previous $S$-orthonormal MO basis,
/// shifting virtual orbital diagonals by `shift_ha` (> 0) to widen the HOMO-LUMO gap.
pub fn solve_roothaan_level_shifted(
    fock: &Matrix64,
    prev_c: &Matrix64,
    n_occ: usize,
    shift_ha: f64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Matrix64)> {
    let mut f_mo = backend.matmul(&prev_c.transpose(), fock)?.matmul(prev_c)?;
    let n_indep = f_mo.nrows();
    for i in n_occ..n_indep {
        f_mo.set(i, i, f_mo.get(i, i) + shift_ha);
    }
    let eig = backend.symmetric_eigh(&f_mo)?;
    let c = backend.matmul(prev_c, &eig.eigenvectors)?;
    Ok((eig.eigenvalues, c))
}

fn build_closed_shell_density(
    mo_coeffs: &Matrix64,
    n_occ: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let n_basis = mo_coeffs.nrows();
    let mut c_occ = Matrix64::zeros(n_basis, n_occ);
    for r in 0..n_basis {
        for c in 0..n_occ {
            c_occ.set(r, c, mo_coeffs.get(r, c));
        }
    }
    let mut p = backend.matmul(&c_occ, &c_occ.transpose())?;
    for r in 0..n_basis {
        for c in 0..n_basis {
            p.set(r, c, 2.0 * p.get(r, c));
        }
    }
    Ok(p)
}

fn build_rhf_fock(h_core: &Matrix64, j: &Matrix64, k: &Matrix64) -> Matrix64 {
    let n = h_core.nrows();
    let mut f = Matrix64::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            f.set(r, c, h_core.get(r, c) + j.get(r, c) - 0.5 * k.get(r, c));
        }
    }
    f
}

pub(crate) fn add_matrices(a: &Matrix64, b: &Matrix64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, a.get(r, c) + b.get(r, c));
        }
    }
    out
}

pub(crate) fn sub_matrices(a: &Matrix64, b: &Matrix64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, a.get(r, c) - b.get(r, c));
        }
    }
    out
}

fn blend_matrices(old: &Matrix64, new: &Matrix64, damp_old: f64) -> Matrix64 {
    let w_new = 1.0 - damp_old;
    let mut out = Matrix64::zeros(old.nrows(), old.ncols());
    for r in 0..old.nrows() {
        for c in 0..old.ncols() {
            out.set(r, c, damp_old * old.get(r, c) + w_new * new.get(r, c));
        }
    }
    out
}

pub(crate) fn rms_difference(a: &Matrix64, b: &Matrix64) -> f64 {
    let n = a.nrows() * a.ncols();
    let mut sum_sq = 0.0;
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            let d = a.get(r, c) - b.get(r, c);
            sum_sq += d * d;
        }
    }
    (sum_sq / (n as f64)).sqrt()
}

fn compute_mulliken_charges(
    molecule: &Molecule,
    basis: &BasisSet,
    density: &Matrix64,
    overlap: &Matrix64,
) -> Result<Vec<f64>> {
    let ps = density.matmul(overlap)?;
    let mut charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    for bf in &basis.functions {
        charges[bf.atom_index] -= ps.get(bf.index, bf.index);
    }
    Ok(charges)
}

fn compute_dipole(
    molecule: &Molecule,
    density: &Matrix64,
    one_e: &OneElectronIntegrals,
) -> Result<([f64; 3], f64)> {
    let nuc = molecule.nuclear_dipole_au();
    let ex = density.frobenius_dot(&one_e.dipole_x)?;
    let ey = density.frobenius_dot(&one_e.dipole_y)?;
    let ez = density.frobenius_dot(&one_e.dipole_z)?;
    let mu = [nuc[0] - ex, nuc[1] - ey, nuc[2] - ez];
    let norm_au = (mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2]).sqrt();
    Ok((mu, norm_au * AU_TO_DEBYE))
}

pub(crate) fn matrix_to_row_major(m: &Matrix64) -> Vec<f64> {
    let mut out = Vec::with_capacity(m.nrows() * m.ncols());
    for r in 0..m.nrows() {
        for c in 0..m.ncols() {
            out.push(m.get(r, c));
        }
    }
    out
}
