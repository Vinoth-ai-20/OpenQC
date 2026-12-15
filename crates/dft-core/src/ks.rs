//! Kohn-Sham DFT quadrature assembly and RKS / UKS self-consistent solvers.

use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use compute_backend::ComputeBackend;
use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
use molecular_integrals::{
    SchwarzMatrix, build_jk_direct, build_k_lr_direct, cartesian_to_spherical_matrix,
    compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::AU_TO_DEBYE;
use quantum_types::{EngineError, ExternalPotential, Result, SpinKind};
use rayon::prelude::*;
use scf_core::diis::DiisExtrapolator;
use scf_core::sad::build_sad_density;
use scf_core::{InitialGuess, ScfCycleRecord};
use serde::{Deserialize, Serialize};

use crate::grid::{GridLevel, GridPoint, MolecularGrid};
use crate::xc::{XcFunctional, evaluate_xc_point_meta};

/// Configuration for Kohn-Sham DFT (`RKS` or `UKS`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftConfig {
    pub functional: XcFunctional,
    pub grid: GridLevel,
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub density_rms_tol: f64,
    pub eri_threshold: f64,
    pub overlap_threshold: f64,
    pub diis_subspace: usize,
    pub guess: InitialGuess,
    /// Optional memory budget in bytes for the in-core ERI cache (`None` forces direct J/K).
    #[serde(default)]
    pub eri_cache_budget_bytes: Option<u64>,
    /// Optional occupied orbitals from a previous geometry for overlap-projected initial guess.
    #[serde(skip)]
    pub reuse_guess: Option<scf_core::OrbitalReuseGuess>,
}

impl Default for DftConfig {
    fn default() -> Self {
        Self {
            functional: XcFunctional::B3lyp,
            grid: GridLevel::UltraFine,
            max_cycles: 128,
            energy_tol: 1.0e-8,
            density_rms_tol: 1.0e-8,
            eri_threshold: 1.0e-12,
            overlap_threshold: DEFAULT_OVERLAP_THRESHOLD,
            diis_subspace: 8,
            guess: InitialGuess::Sad,
            eri_cache_budget_bytes: None,
            reuse_guess: None,
        }
    }
}

/// Converged Kohn-Sham DFT result (supports both restricted and unrestricted spin).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftResult {
    pub functional: XcFunctional,
    pub spin_kind: SpinKind,
    pub n_electrons: usize,
    pub n_alpha: usize,
    pub n_beta: usize,
    pub n_basis: usize,
    pub n_independent: usize,
    pub grid_points: usize,
    pub grid_integrated_electrons: f64,
    pub nuclear_repulsion_ha: f64,
    pub xc_energy_ha: f64,
    pub total_energy_ha: f64,
    pub converged: bool,
    pub cycles: Vec<ScfCycleRecord>,
    pub alpha_orbital_energies_ha: Vec<f64>,
    pub beta_orbital_energies_ha: Option<Vec<f64>>,
    pub alpha_mo_coefficients: Vec<f64>,
    pub beta_mo_coefficients: Option<Vec<f64>>,
    pub alpha_density_matrix: Vec<f64>,
    pub beta_density_matrix: Option<Vec<f64>>,
    pub mulliken_charges: Vec<f64>,
    pub dipole_au: [f64; 3],
    pub dipole_debye: f64,
}

/// Execute Restricted Kohn-Sham (RKS) DFT.
pub fn run_rks<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rks_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute RKS DFT with an optional external density-dependent potential (e.g., PCM).
pub fn run_rks_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    if n_alpha != n_beta {
        return Err(EngineError::UnsupportedFeature(
            "RKS requires closed-shell singlet; use UKS for open-shell systems".into(),
        ));
    }
    let n_occ = n_alpha;
    let n_basis = basis.n_basis();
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
    let grid = {
        let _g =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::DftGridBuild);
        MolecularGrid::build(molecule, config.grid)
    };
    let pre_grid = {
        let _ao =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::AoValuesOnGrid);
        let sph_mats = precompute_sph_mats(basis);
        PrecomputedGridAo::build(basis, &sph_mats, &grid.points, config.functional.is_gga())?
    };
    quantum_types::stage_timers::inc_grid(grid.points.len() as u64, pre_grid.batches.len() as u64);
    let e_nn = molecule.nuclear_repulsion_energy();

    let mut density = Matrix64::zeros(n_basis, n_basis);
    let mut eps = vec![0.0; n_indep];
    let mut mo = Matrix64::zeros(n_basis, n_indep);
    let mut cycles = Vec::with_capacity(32);
    let mut converged = false;
    let mut prev_energy = 0.0;
    let mut final_xc_energy = 0.0;
    let mut final_ne_grid = 0.0;

    let c_hf = config.functional.hf_exchange_fraction();
    let rsh = config.functional.rsh_params();
    let eri_cache = molecular_integrals::try_build_eri_cache(
        basis,
        &schwarz,
        config.eri_threshold,
        None,
        config.eri_cache_budget_bytes,
    )?;
    let rsh_eri_cache = match (rsh, config.eri_cache_budget_bytes) {
        (Some((omega, cx_sr, cx_lr)), Some(total_budget)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
            let used = eri_cache.as_ref().map_or(0, |c| c.bytes_used);
            let rem = total_budget.saturating_sub(used);
            molecular_integrals::try_build_eri_cache(
                basis,
                &schwarz,
                config.eri_threshold,
                Some(omega),
                Some(rem),
            )?
        }
        _ => None,
    };

    let try_reuse = config.reuse_guess.is_some() && scf_core::guess_reuse_enabled();
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                if let Some(c_prime) = scf_core::project_occupied_orbitals(
                    &reuse.c_occ_alpha,
                    &one_e.overlap,
                    backend,
                )? {
                    let cc = backend.matmul(&c_prime, &c_prime.transpose())?;
                    Some(scale_mat(&cc, 2.0))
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
        density = match projected {
            Some(p) => p,
            None => build_sad_density(molecule, basis, backend)?,
        };
        eps.fill(0.0);
        mo = Matrix64::zeros(n_basis, n_indep);
        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_xc_energy = 0.0;
        final_ne_grid = 0.0;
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

            let (j_mat, k_mat) = if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &density)?
            } else {
                build_jk_direct(basis, &schwarz, &density, config.eri_threshold)?
            };
            let k_lr_mat = match rsh {
                Some((omega, cx_sr, cx_lr)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
                    let (_, k_lr) = if let Some(ref rsh_cache) = rsh_eri_cache {
                        rsh_cache.contract_jk(basis, &density)?
                    } else {
                        let k = build_k_lr_direct(
                            basis,
                            &schwarz,
                            &density,
                            config.eri_threshold,
                            omega,
                        )?;
                        (Matrix64::zeros(n_basis, n_basis), k)
                    };
                    Some((cx_lr - cx_sr, k_lr))
                }
                _ => None,
            };
            let (e_xc, ne_grid, v_xc) =
                evaluate_vxc_restricted_pre(&pre_grid, &density, config.functional, backend)?;

            let (f_orth, total_energy, elec_energy, delta_e, max_diis_err) = {
                let _la = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DiisAndLinearAlgebra,
                );
                let mut fock = Matrix64::zeros(n_basis, n_basis);
                let mut h_plus_jk = Matrix64::zeros(n_basis, n_basis);
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        let k_lr_term = k_lr_mat
                            .as_ref()
                            .map_or(0.0, |(c_lr, m)| c_lr * m.get(r, c));
                        let k_eff = 0.5 * (c_hf * k_mat.get(r, c) + k_lr_term);
                        let h_jk =
                            one_e.core_hamiltonian.get(r, c) + 0.5 * (j_mat.get(r, c) - k_eff);
                        h_plus_jk.set(r, c, h_jk);
                        fock.set(
                            r,
                            c,
                            one_e.core_hamiltonian.get(r, c) + j_mat.get(r, c) - k_eff
                                + v_xc.get(r, c),
                        );
                    }
                }

                let mut elec_energy = density.frobenius_dot(&h_plus_jk)? + e_xc;
                if let Some(ext) = ext_pot {
                    let (e_ext, v_ext) = ext.evaluate(&to_row_major(&density), n_basis)?;
                    elec_energy += e_ext;
                    let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            fock.set(r, c, fock.get(r, c) + v_mat.get(r, c));
                        }
                    }
                }
                let total_energy = elec_energy + e_nn;
                let delta_e = if cycle == 1 {
                    elec_energy
                } else {
                    total_energy - prev_energy
                };

                let fps = backend.matmul(&fock, &density)?.matmul(&one_e.overlap)?;
                let err_ao = sub_mats(&fps, &fps.transpose());
                let err_orth = ortho.x.transpose().matmul(&err_ao)?.matmul(&ortho.x)?;
                let (maybe_f, max_diis_err) = diis.push_and_extrapolate(fock.clone(), err_orth);
                let f_step = maybe_f.unwrap_or(fock);

                let f_orth = backend
                    .matmul(&ortho.x.transpose(), &f_step)?
                    .matmul(&ortho.x)?;
                (f_orth, total_energy, elec_energy, delta_e, max_diis_err)
            };
            let eig = {
                let _diag = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::Diagonalization,
                );
                backend.symmetric_eigh(&f_orth)?
            };
            let (new_mo, new_density) = {
                let _dens = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DensityBuild,
                );
                let new_mo = backend.matmul(&ortho.x, &eig.eigenvectors)?;
                let new_density = build_closed_density(&new_mo, n_occ, backend)?;
                (new_mo, new_density)
            };
            let rms_dp = rms_diff(&new_density, &density);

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

            eps = eig.eigenvalues;
            mo = new_mo;
            density = new_density;
            prev_energy = total_energy;
            final_xc_energy = e_xc;
            final_ne_grid = ne_grid;

            if cycle > 1 && delta_e.abs() < config.energy_tol && rms_dp < config.density_rms_tol {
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
            "RKS DFT failed to converge within {} cycles",
            config.max_cycles
        )));
    }

    let ps = density.matmul(&one_e.overlap)?;
    let mut mulliken_charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    for bf in &basis.functions {
        mulliken_charges[bf.atom_index] -= ps.get(bf.index, bf.index);
    }

    let nuc = molecule.nuclear_dipole_au();
    let dipole_au = [
        nuc[0] - density.frobenius_dot(&one_e.dipole_x)?,
        nuc[1] - density.frobenius_dot(&one_e.dipole_y)?,
        nuc[2] - density.frobenius_dot(&one_e.dipole_z)?,
    ];
    let dipole_debye =
        (dipole_au[0].powi(2) + dipole_au[1].powi(2) + dipole_au[2].powi(2)).sqrt() * AU_TO_DEBYE;

    Ok(DftResult {
        functional: config.functional,
        spin_kind: SpinKind::Restricted,
        n_electrons: 2 * n_occ,
        n_alpha: n_occ,
        n_beta: n_occ,
        n_basis,
        n_independent: n_indep,
        grid_points: grid.points.len(),
        grid_integrated_electrons: final_ne_grid,
        nuclear_repulsion_ha: e_nn,
        xc_energy_ha: final_xc_energy,
        total_energy_ha: prev_energy,
        converged,
        cycles,
        alpha_orbital_energies_ha: eps,
        beta_orbital_energies_ha: None,
        alpha_mo_coefficients: to_row_major(&mo),
        beta_mo_coefficients: None,
        alpha_density_matrix: to_row_major(&density),
        beta_density_matrix: None,
        mulliken_charges,
        dipole_au,
        dipole_debye,
    })
}

/// Execute Unrestricted Kohn-Sham (UKS) DFT.
pub fn run_uks<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_uks_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute UKS DFT with an optional external density-dependent potential (e.g., PCM).
pub fn run_uks_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    let n_elec = n_alpha + n_beta;
    let n_basis = basis.n_basis();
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
    let grid = {
        let _g =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::DftGridBuild);
        MolecularGrid::build(molecule, config.grid)
    };
    let pre_grid = {
        let _ao =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::AoValuesOnGrid);
        let sph_mats = precompute_sph_mats(basis);
        PrecomputedGridAo::build(basis, &sph_mats, &grid.points, config.functional.is_gga())?
    };
    quantum_types::stage_timers::inc_grid(grid.points.len() as u64, pre_grid.batches.len() as u64);
    let e_nn = molecule.nuclear_repulsion_energy();

    let mut pa = Matrix64::zeros(n_basis, n_basis);
    let mut pb = Matrix64::zeros(n_basis, n_basis);

    let mut eps_a = vec![0.0; n_indep];
    let mut eps_b = vec![0.0; n_indep];
    let mut ca = Matrix64::zeros(n_basis, n_indep);
    let mut cb = Matrix64::zeros(n_basis, n_indep);
    let mut cycles = Vec::with_capacity(32);
    let mut converged = false;
    let mut prev_energy = 0.0;
    let mut final_xc_energy = 0.0;
    let mut final_ne_grid = 0.0;
    let c_hf = config.functional.hf_exchange_fraction();
    let rsh = config.functional.rsh_params();
    let eri_cache = molecular_integrals::try_build_eri_cache(
        basis,
        &schwarz,
        config.eri_threshold,
        None,
        config.eri_cache_budget_bytes,
    )?;
    let rsh_eri_cache = match (rsh, config.eri_cache_budget_bytes) {
        (Some((omega, cx_sr, cx_lr)), Some(total_budget)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
            let used = eri_cache.as_ref().map_or(0, |c| c.bytes_used);
            let rem = total_budget.saturating_sub(used);
            molecular_integrals::try_build_eri_cache(
                basis,
                &schwarz,
                config.eri_threshold,
                Some(omega),
                Some(rem),
            )?
        }
        _ => None,
    };

    let try_reuse = config.reuse_guess.is_some() && scf_core::guess_reuse_enabled();
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                let pa_opt = scf_core::project_occupied_orbitals(
                    &reuse.c_occ_alpha,
                    &one_e.overlap,
                    backend,
                )?;
                let pb_opt = match &reuse.c_occ_beta {
                    Some(cb_occ) => {
                        scf_core::project_occupied_orbitals(cb_occ, &one_e.overlap, backend)?
                    }
                    None if n_beta == 0 => Some(Matrix64::zeros(n_basis, 0)),
                    None => None,
                };
                match (pa_opt, pb_opt) {
                    (Some(ca_p), Some(cb_p)) => Some((
                        backend.matmul(&ca_p, &ca_p.transpose())?,
                        backend.matmul(&cb_p, &cb_p.transpose())?,
                    )),
                    _ => None,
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
        (pa, pb) = match projected {
            Some(pair) => pair,
            None => {
                let p_sad = build_sad_density(molecule, basis, backend)?;
                (
                    scale_mat(&p_sad, (n_alpha as f64) / (n_elec as f64)),
                    scale_mat(&p_sad, (n_beta as f64) / (n_elec as f64)),
                )
            }
        };
        eps_a.fill(0.0);
        eps_b.fill(0.0);
        ca = Matrix64::zeros(n_basis, n_indep);
        cb = Matrix64::zeros(n_basis, n_indep);
        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_xc_energy = 0.0;
        final_ne_grid = 0.0;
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

            let (j_a, k_a) = if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &pa)?
            } else {
                build_jk_direct(basis, &schwarz, &pa, config.eri_threshold)?
            };
            let (j_b, k_b) = if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &pb)?
            } else {
                build_jk_direct(basis, &schwarz, &pb, config.eri_threshold)?
            };
            let k_lr_ab = match rsh {
                Some((omega, cx_sr, cx_lr)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
                    let (k_lr_a, k_lr_b) = if let Some(ref rsh_cache) = rsh_eri_cache {
                        (
                            rsh_cache.contract_jk(basis, &pa)?.1,
                            rsh_cache.contract_jk(basis, &pb)?.1,
                        )
                    } else {
                        (
                            build_k_lr_direct(basis, &schwarz, &pa, config.eri_threshold, omega)?,
                            build_k_lr_direct(basis, &schwarz, &pb, config.eri_threshold, omega)?,
                        )
                    };
                    Some((cx_lr - cx_sr, k_lr_a, k_lr_b))
                }
                _ => None,
            };
            let (e_xc, ne_grid, v_xca, v_xcb) =
                evaluate_vxc_unrestricted_pre(&pre_grid, &pa, &pb, config.functional, backend)?;

            let mut fa = Matrix64::zeros(n_basis, n_basis);
            let mut fb = Matrix64::zeros(n_basis, n_basis);
            let mut p_tot = Matrix64::zeros(n_basis, n_basis);
            let mut e_one_coul_x = 0.0;
            for r in 0..n_basis {
                for c in 0..n_basis {
                    let pa_rc = pa.get(r, c);
                    let pb_rc = pb.get(r, c);
                    let pt_rc = pa_rc + pb_rc;
                    p_tot.set(r, c, pt_rc);
                    let h = one_e.core_hamiltonian.get(r, c);
                    let jt = j_a.get(r, c) + j_b.get(r, c);
                    let ka_lr = k_lr_ab.as_ref().map_or(0.0, |(d, ma, _)| d * ma.get(r, c));
                    let kb_lr = k_lr_ab.as_ref().map_or(0.0, |(d, _, mb)| d * mb.get(r, c));
                    let ka_eff = c_hf * k_a.get(r, c) + ka_lr;
                    let kb_eff = c_hf * k_b.get(r, c) + kb_lr;
                    e_one_coul_x +=
                        pt_rc * (h + 0.5 * jt) - 0.5 * (pa_rc * ka_eff + pb_rc * kb_eff);
                    fa.set(r, c, h + jt - ka_eff + v_xca.get(r, c));
                    fb.set(r, c, h + jt - kb_eff + v_xcb.get(r, c));
                }
            }

            let mut elec_energy = e_one_coul_x + e_xc;
            if let Some(ext) = ext_pot {
                let (e_ext, v_ext) = ext.evaluate(&to_row_major(&p_tot), n_basis)?;
                elec_energy += e_ext;
                let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        let v = v_mat.get(r, c);
                        fa.set(r, c, fa.get(r, c) + v);
                        fb.set(r, c, fb.get(r, c) + v);
                    }
                }
            }
            let total_energy = elec_energy + e_nn;
            let delta_e = if cycle == 1 {
                elec_energy
            } else {
                total_energy - prev_energy
            };

            let err_a = ortho
                .x
                .transpose()
                .matmul(&sub_mats(
                    &backend.matmul(&fa, &pa)?.matmul(&one_e.overlap)?,
                    &backend
                        .matmul(&fa, &pa)?
                        .matmul(&one_e.overlap)?
                        .transpose(),
                ))?
                .matmul(&ortho.x)?;
            let err_b = ortho
                .x
                .transpose()
                .matmul(&sub_mats(
                    &backend.matmul(&fb, &pb)?.matmul(&one_e.overlap)?,
                    &backend
                        .matmul(&fb, &pb)?
                        .matmul(&one_e.overlap)?
                        .transpose(),
                ))?
                .matmul(&ortho.x)?;

            let (maybe_f, max_diis_err) =
                diis.push_and_extrapolate(stack_vert(&fa, &fb), stack_vert(&err_a, &err_b));
            let (fa_s, fb_s) = match maybe_f {
                Some(ref st) => split_vert(st, n_basis),
                None => (fa, fb),
            };

            let (ea, new_ca) = solve_one(&fa_s, &ortho.x, backend)?;
            let (eb, new_cb) = solve_one(&fb_s, &ortho.x, backend)?;
            let new_pa = build_occ_dens(&new_ca, n_alpha, backend)?;
            let new_pb = build_occ_dens(&new_cb, n_beta, backend)?;
            let rms_dp = 0.5 * (rms_diff(&new_pa, &pa) + rms_diff(&new_pb, &pb));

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

            eps_a = ea;
            eps_b = eb;
            ca = new_ca;
            cb = new_cb;
            pa = new_pa;
            pb = new_pb;
            prev_energy = total_energy;
            final_xc_energy = e_xc;
            final_ne_grid = ne_grid;

            if cycle > 1 && delta_e.abs() < config.energy_tol && rms_dp < config.density_rms_tol {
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
            "UKS DFT failed to converge within {} cycles",
            config.max_cycles
        )));
    }

    let mut p_tot = Matrix64::zeros(n_basis, n_basis);
    for r in 0..n_basis {
        for c in 0..n_basis {
            p_tot.set(r, c, pa.get(r, c) + pb.get(r, c));
        }
    }
    let ps = p_tot.matmul(&one_e.overlap)?;
    let mut mulliken_charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    for bf in &basis.functions {
        mulliken_charges[bf.atom_index] -= ps.get(bf.index, bf.index);
    }
    let nuc = molecule.nuclear_dipole_au();
    let dipole_au = [
        nuc[0] - p_tot.frobenius_dot(&one_e.dipole_x)?,
        nuc[1] - p_tot.frobenius_dot(&one_e.dipole_y)?,
        nuc[2] - p_tot.frobenius_dot(&one_e.dipole_z)?,
    ];
    let dipole_debye =
        (dipole_au[0].powi(2) + dipole_au[1].powi(2) + dipole_au[2].powi(2)).sqrt() * AU_TO_DEBYE;

    Ok(DftResult {
        functional: config.functional,
        spin_kind: SpinKind::Unrestricted,
        n_electrons: n_elec,
        n_alpha,
        n_beta,
        n_basis,
        n_independent: n_indep,
        grid_points: grid.points.len(),
        grid_integrated_electrons: final_ne_grid,
        nuclear_repulsion_ha: e_nn,
        xc_energy_ha: final_xc_energy,
        total_energy_ha: prev_energy,
        converged,
        cycles,
        alpha_orbital_energies_ha: eps_a,
        beta_orbital_energies_ha: Some(eps_b),
        alpha_mo_coefficients: to_row_major(&ca),
        beta_mo_coefficients: Some(to_row_major(&cb)),
        alpha_density_matrix: to_row_major(&pa),
        beta_density_matrix: Some(to_row_major(&pb)),
        mulliken_charges,
        dipole_au,
        dipole_debye,
    })
}

struct GridBatchAo {
    weights: Vec<f64>,
    phi: Matrix64,
    gx: Option<Matrix64>,
    gy: Option<Matrix64>,
    gz: Option<Matrix64>,
}

struct PrecomputedGridAo {
    n_basis: usize,
    batches: Vec<GridBatchAo>,
}

impl PrecomputedGridAo {
    fn build(
        basis: &BasisSet,
        sph_mats: &[Option<(usize, usize, Vec<f64>)>],
        points: &[GridPoint],
        need_grad: bool,
    ) -> Result<Self> {
        const CHUNK_PTS: usize = 2048;
        let n = basis.n_basis();
        let batches: Result<Vec<GridBatchAo>> = points
            .par_chunks(CHUNK_PTS)
            .filter_map(|chunk| {
                let mut weights = Vec::with_capacity(chunk.len());
                let mut phi_flat = Vec::with_capacity(chunk.len() * n);
                let mut gx_flat = Vec::new();
                let mut gy_flat = Vec::new();
                let mut gz_flat = Vec::new();

                let mut phi_pt = vec![0.0_f64; n];
                let mut tmp_x = vec![0.0_f64; n];
                let mut tmp_y = vec![0.0_f64; n];
                let mut tmp_z = vec![0.0_f64; n];

                for pt in chunk {
                    eval_ao_and_grad(
                        pt.coords_bohr,
                        basis,
                        sph_mats,
                        need_grad,
                        &mut phi_pt,
                        &mut tmp_x,
                        &mut tmp_y,
                        &mut tmp_z,
                    );
                    let max_phi = phi_pt.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
                    if max_phi < 1.0e-13 {
                        continue;
                    }
                    weights.push(pt.weight);
                    phi_flat.extend_from_slice(&phi_pt);
                    if need_grad {
                        gx_flat.extend_from_slice(&tmp_x);
                        gy_flat.extend_from_slice(&tmp_y);
                        gz_flat.extend_from_slice(&tmp_z);
                    }
                }

                let p = weights.len();
                if p == 0 {
                    return None;
                }
                let res = (|| -> Result<GridBatchAo> {
                    Ok(GridBatchAo {
                        weights,
                        phi: Matrix64::from_row_major(p, n, &phi_flat)?,
                        gx: if need_grad {
                            Some(Matrix64::from_row_major(p, n, &gx_flat)?)
                        } else {
                            None
                        },
                        gy: if need_grad {
                            Some(Matrix64::from_row_major(p, n, &gy_flat)?)
                        } else {
                            None
                        },
                        gz: if need_grad {
                            Some(Matrix64::from_row_major(p, n, &gz_flat)?)
                        } else {
                            None
                        },
                    })
                })();
                Some(res)
            })
            .collect();

        Ok(Self {
            n_basis: n,
            batches: batches?,
        })
    }
}

fn evaluate_vxc_restricted_pre(
    pre: &PrecomputedGridAo,
    density: &Matrix64,
    func: XcFunctional,
    backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Matrix64)> {
    let half_d = scale_mat(density, 0.5);
    let (e_xc, ne_grid, va, _) =
        evaluate_vxc_spin_pair_pre(pre, &half_d, &half_d, func, false, backend)?;
    Ok((e_xc, ne_grid, va))
}

fn evaluate_vxc_unrestricted_pre(
    pre: &PrecomputedGridAo,
    pa: &Matrix64,
    pb: &Matrix64,
    func: XcFunctional,
    backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Matrix64, Matrix64)> {
    let (e_xc, ne_grid, va, vb_opt) = evaluate_vxc_spin_pair_pre(pre, pa, pb, func, true, backend)?;
    let vb = vb_opt.unwrap_or_else(|| Matrix64::zeros(pre.n_basis, pre.n_basis));
    Ok((e_xc, ne_grid, va, vb))
}

fn eval_batch_vxc(
    batch: &GridBatchAo,
    n: usize,
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    polarized: bool,
    backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Vec<f64>, Vec<f64>)> {
    let p = batch.weights.len();
    let need_grad = func.is_gga();
    let is_meta = func.is_meta_gga();
    let mut va_acc = vec![0.0_f64; n * n];
    let mut vb_acc = if polarized {
        vec![0.0_f64; n * n]
    } else {
        Vec::new()
    };
    if p == 0 {
        return Ok((0.0, 0.0, va_acc, vb_acc));
    }

    let t_a = backend.matmul(&batch.phi, da)?;
    let rho_a_vec = backend.row_dot(&batch.phi, &t_a)?;

    let (gax_vec, gay_vec, gaz_vec, tau_a_vec) =
        if let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
            let rx = backend.row_dot(gx, &t_a)?;
            let ry = backend.row_dot(gy, &t_a)?;
            let rz = backend.row_dot(gz, &t_a)?;
            let ta_v = if is_meta {
                let uax = backend.matmul(gx, da)?;
                let uay = backend.matmul(gy, da)?;
                let uaz = backend.matmul(gz, da)?;
                let txx = backend.row_dot(gx, &uax)?;
                let tyy = backend.row_dot(gy, &uay)?;
                let tzz = backend.row_dot(gz, &uaz)?;
                (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
            } else {
                Vec::new()
            };
            (rx, ry, rz, ta_v)
        } else {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        };

    let (rho_b_vec, gbx_vec, gby_vec, gbz_vec, tau_b_vec) = if polarized {
        let t_b = backend.matmul(&batch.phi, db)?;
        let rb = backend.row_dot(&batch.phi, &t_b)?;
        let (bx, by, bz, tb_v) =
            if let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
                let rx = backend.row_dot(gx, &t_b)?;
                let ry = backend.row_dot(gy, &t_b)?;
                let rz = backend.row_dot(gz, &t_b)?;
                let tb_vec = if is_meta {
                    let ubx = backend.matmul(gx, db)?;
                    let uby = backend.matmul(gy, db)?;
                    let ubz = backend.matmul(gz, db)?;
                    let txx = backend.row_dot(gx, &ubx)?;
                    let tyy = backend.row_dot(gy, &uby)?;
                    let tzz = backend.row_dot(gz, &ubz)?;
                    (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
                } else {
                    Vec::new()
                };
                (rx, ry, rz, tb_vec)
            } else {
                (Vec::new(), Vec::new(), Vec::new(), Vec::new())
            };
        (rb, bx, by, bz, tb_v)
    } else {
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new())
    };

    let mut e_tot = 0.0_f64;
    let mut ne_tot = 0.0_f64;
    let mut ya_flat = vec![0.0_f64; p * n];
    let mut yb_flat = if polarized {
        vec![0.0_f64; p * n]
    } else {
        Vec::new()
    };
    let mut tau_w_a = if is_meta {
        vec![0.0_f64; p]
    } else {
        Vec::new()
    };
    let mut tau_w_b = if is_meta && polarized {
        vec![0.0_f64; p]
    } else {
        Vec::new()
    };

    for g in 0..p {
        let w = batch.weights[g];
        let ra = rho_a_vec[g];
        let rb = if polarized { rho_b_vec[g] } else { ra };
        ne_tot += w * (ra + rb);
        if ra + rb < 1.0e-18 {
            continue;
        }
        let (gra, grb, gaa, gab, gbb) = if need_grad {
            let ga = [2.0 * gax_vec[g], 2.0 * gay_vec[g], 2.0 * gaz_vec[g]];
            let gb = if polarized {
                [2.0 * gbx_vec[g], 2.0 * gby_vec[g], 2.0 * gbz_vec[g]]
            } else {
                ga
            };
            let aa = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
            let ab = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
            let bb = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
            (ga, gb, aa, ab, bb)
        } else {
            ([0.0; 3], [0.0; 3], 0.0, 0.0, 0.0)
        };
        let ta_val = if is_meta { tau_a_vec[g] } else { 0.0 };
        let tb_val = if is_meta {
            if polarized { tau_b_vec[g] } else { ta_val }
        } else {
            0.0
        };

        let xc = evaluate_xc_point_meta(func, ra, rb, gaa, gab, gbb, ta_val, tb_val);
        e_tot += w * xc.e_xc;
        if is_meta {
            tau_w_a[g] = 0.5 * w * xc.v_tau_alpha;
            if polarized {
                tau_w_b[g] = 0.5 * w * xc.v_tau_beta;
            }
        }

        let half_w_va = 0.5 * w * xc.v_rho_alpha;
        let row_off = g * n;
        if let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
            let caa_x = w * (2.0 * xc.v_gamma_aa * gra[0] + xc.v_gamma_ab * grb[0]);
            let caa_y = w * (2.0 * xc.v_gamma_aa * gra[1] + xc.v_gamma_ab * grb[1]);
            let caa_z = w * (2.0 * xc.v_gamma_aa * gra[2] + xc.v_gamma_ab * grb[2]);
            for u in 0..n {
                ya_flat[row_off + u] = half_w_va * batch.phi.get(g, u)
                    + caa_x * gx.get(g, u)
                    + caa_y * gy.get(g, u)
                    + caa_z * gz.get(g, u);
            }
            if polarized {
                let half_w_vb = 0.5 * w * xc.v_rho_beta;
                let cbb_x = w * (2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0]);
                let cbb_y = w * (2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1]);
                let cbb_z = w * (2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2]);
                for u in 0..n {
                    yb_flat[row_off + u] = half_w_vb * batch.phi.get(g, u)
                        + cbb_x * gx.get(g, u)
                        + cbb_y * gy.get(g, u)
                        + cbb_z * gz.get(g, u);
                }
            }
        } else {
            for u in 0..n {
                ya_flat[row_off + u] = half_w_va * batch.phi.get(g, u);
            }
            if polarized {
                let half_w_vb = 0.5 * w * xc.v_rho_beta;
                for u in 0..n {
                    yb_flat[row_off + u] = half_w_vb * batch.phi.get(g, u);
                }
            }
        }
    }

    let ya_mat = Matrix64::from_row_major(p, n, &ya_flat)?;
    let ma = backend.matmul_at_b(&ya_mat, &batch.phi)?;
    for r in 0..n {
        for c in 0..n {
            va_acc[r * n + c] += ma.get(r, c) + ma.get(c, r);
        }
    }

    if polarized {
        let yb_mat = Matrix64::from_row_major(p, n, &yb_flat)?;
        let mb = backend.matmul_at_b(&yb_mat, &batch.phi)?;
        for r in 0..n {
            for c in 0..n {
                vb_acc[r * n + c] += mb.get(r, c) + mb.get(c, r);
            }
        }
    }

    if is_meta && let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
        for gmat in [gx, gy, gz] {
            let mut z_flat = vec![0.0_f64; p * n];
            for g in 0..p {
                let s = tau_w_a[g];
                if s != 0.0 {
                    for u in 0..n {
                        z_flat[g * n + u] = s * gmat.get(g, u);
                    }
                }
            }
            let z_mat = Matrix64::from_row_major(p, n, &z_flat)?;
            let mt = backend.matmul_at_b(&z_mat, gmat)?;
            for i in 0..n {
                for j in 0..n {
                    va_acc[i * n + j] += mt.get(i, j);
                }
            }
            if polarized {
                let mut zb_flat = vec![0.0_f64; p * n];
                for g in 0..p {
                    let s = tau_w_b[g];
                    if s != 0.0 {
                        for u in 0..n {
                            zb_flat[g * n + u] = s * gmat.get(g, u);
                        }
                    }
                }
                let zb_mat = Matrix64::from_row_major(p, n, &zb_flat)?;
                let mtb = backend.matmul_at_b(&zb_mat, gmat)?;
                for i in 0..n {
                    for j in 0..n {
                        vb_acc[i * n + j] += mtb.get(i, j);
                    }
                }
            }
        }
    }

    Ok((e_tot, ne_tot, va_acc, vb_acc))
}

fn evaluate_vxc_spin_pair_pre(
    pre: &PrecomputedGridAo,
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    polarized: bool,
    backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Matrix64, Option<Matrix64>)> {
    let _xc_stage = quantum_types::stage_timers::parallel_scope(
        quantum_types::stage_timers::Stage::XcEvaluation,
    );
    let n = pre.n_basis;
    let is_cpu = backend.capabilities().backend == compute_backend::BackendKind::CpuReference;
    let cpu_fallback = if is_cpu {
        None
    } else {
        Some(compute_backend::CpuReferenceBackend::detect())
    };
    let xc_backend: &dyn ComputeBackend = match &cpu_fallback {
        Some(cpu) => cpu,
        None => backend,
    };
    let (e_tot, ne_tot, va_acc, vb_acc) = pre
        .batches
        .par_iter()
        .map(|batch| {
            let _busy = quantum_types::stage_timers::thread_busy_scope(
                quantum_types::stage_timers::Stage::XcEvaluation,
            );
            quantum_types::check_cancelled(None)?;
            eval_batch_vxc(batch, n, da, db, func, polarized, xc_backend)
        })
        .try_reduce(
            || {
                (
                    0.0,
                    0.0,
                    vec![0.0_f64; n * n],
                    if polarized {
                        vec![0.0_f64; n * n]
                    } else {
                        Vec::new()
                    },
                )
            },
            |(ea, nea, mut vaa, mut vba), (eb, neb, vab, vbb)| {
                for i in 0..vaa.len() {
                    vaa[i] += vab[i];
                }
                for i in 0..vba.len() {
                    vba[i] += vbb[i];
                }
                Ok((ea + eb, nea + neb, vaa, vba))
            },
        )?;

    let va_mat = Matrix64::from_row_major(n, n, &va_acc)?;
    let vb_mat = if polarized {
        Some(Matrix64::from_row_major(n, n, &vb_acc)?)
    } else {
        None
    };
    Ok((e_tot, ne_tot, va_mat, vb_mat))
}

#[allow(clippy::too_many_arguments)]
fn eval_ao_and_grad(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        let nf = shell.n_functions();
        eval_shell_and_grad(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            need_grad,
            &mut phi_out[off..off + nf],
            &mut gx_out[off..off + nf],
            &mut gy_out[off..off + nf],
            &mut gz_out[off..off + nf],
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_shell_and_grad(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let dx = r[0] - shell.center_bohr.0[0];
    let dy = r[1] - shell.center_bohr.0[1];
    let dz = r[2] - shell.center_bohr.0[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    let tuples = cartesian_tuples(shell.angular_momentum.0);
    let nc = tuples.len();
    let mut c_val = vec![0.0; nc];
    let mut c_gx = vec![0.0; nc];
    let mut c_gy = vec![0.0; nc];
    let mut c_gz = vec![0.0; nc];

    for prim in &shell.primitives {
        let exp_val = (-prim.exponent * r2).exp();
        if exp_val < 1.0e-18 {
            continue;
        }
        let rad = prim.coefficient * exp_val;
        let two_a = 2.0 * prim.exponent;
        for (ic, &[lx, ly, lz]) in tuples.iter().enumerate() {
            let norm = cartesian_normalization(prim.exponent, lx, ly, lz);
            let w = rad * norm;
            let px = dx.powi(i32::from(lx));
            let py = dy.powi(i32::from(ly));
            let pz = dz.powi(i32::from(lz));
            c_val[ic] += w * px * py * pz;

            if need_grad {
                let dpx = if lx > 0 {
                    f64::from(lx) * dx.powi(i32::from(lx - 1))
                } else {
                    0.0
                } - two_a * dx * px;
                let dpy = if ly > 0 {
                    f64::from(ly) * dy.powi(i32::from(ly - 1))
                } else {
                    0.0
                } - two_a * dy * py;
                let dpz = if lz > 0 {
                    f64::from(lz) * dz.powi(i32::from(lz - 1))
                } else {
                    0.0
                } - two_a * dz * pz;
                c_gx[ic] += w * dpx * py * pz;
                c_gy[ic] += w * px * dpy * pz;
                c_gz[ic] += w * px * py * dpz;
            }
        }
    }

    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut v = 0.0;
            let mut vx = 0.0;
            let mut vy = 0.0;
            let mut vz = 0.0;
            for j in 0..nc {
                let m = mat[i * nc + j];
                v += m * c_val[j];
                if need_grad {
                    vx += m * c_gx[j];
                    vy += m * c_gy[j];
                    vz += m * c_gz[j];
                }
            }
            phi_out[i] = v;
            if need_grad {
                gx_out[i] = vx;
                gy_out[i] = vy;
                gz_out[i] = vz;
            }
        }
    } else {
        phi_out.copy_from_slice(&c_val);
        if need_grad {
            gx_out.copy_from_slice(&c_gx);
            gy_out.copy_from_slice(&c_gy);
            gz_out.copy_from_slice(&c_gz);
        }
    }
}

fn precompute_sph_mats(basis: &BasisSet) -> Vec<Option<(usize, usize, Vec<f64>)>> {
    basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("valid L"))
            } else {
                None
            }
        })
        .collect()
}

fn solve_one(
    f: &Matrix64,
    x: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Matrix64)> {
    let fo = backend.matmul(&x.transpose(), f)?.matmul(x)?;
    let eig = backend.symmetric_eigh(&fo)?;
    let c = backend.matmul(x, &eig.eigenvectors)?;
    Ok((eig.eigenvalues, c))
}

fn build_closed_density(
    mo: &Matrix64,
    n_occ: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let mut d = build_occ_dens(mo, n_occ, backend)?;
    for r in 0..d.nrows() {
        for c in 0..d.ncols() {
            d.set(r, c, 2.0 * d.get(r, c));
        }
    }
    Ok(d)
}

fn build_occ_dens(mo: &Matrix64, n_occ: usize, backend: &dyn ComputeBackend) -> Result<Matrix64> {
    let n = mo.nrows();
    if n_occ == 0 {
        return Ok(Matrix64::zeros(n, n));
    }
    let mut co = Matrix64::zeros(n, n_occ);
    for r in 0..n {
        for c in 0..n_occ {
            co.set(r, c, mo.get(r, c));
        }
    }
    backend.matmul(&co, &co.transpose())
}

fn sub_mats(a: &Matrix64, b: &Matrix64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, a.get(r, c) - b.get(r, c));
        }
    }
    out
}

fn scale_mat(a: &Matrix64, f: f64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, f * a.get(r, c));
        }
    }
    out
}

fn stack_vert(top: &Matrix64, bot: &Matrix64) -> Matrix64 {
    let (n, m) = (top.nrows(), top.ncols());
    let mut out = Matrix64::zeros(2 * n, m);
    for r in 0..n {
        for c in 0..m {
            out.set(r, c, top.get(r, c));
            out.set(n + r, c, bot.get(r, c));
        }
    }
    out
}

fn split_vert(st: &Matrix64, n: usize) -> (Matrix64, Matrix64) {
    let m = st.ncols();
    let (mut top, mut bot) = (Matrix64::zeros(n, m), Matrix64::zeros(n, m));
    for r in 0..n {
        for c in 0..m {
            top.set(r, c, st.get(r, c));
            bot.set(r, c, st.get(n + r, c));
        }
    }
    (top, bot)
}

fn rms_diff(a: &Matrix64, b: &Matrix64) -> f64 {
    let mut acc = 0.0;
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            let d = a.get(r, c) - b.get(r, c);
            acc += d * d;
        }
    }
    (acc / (a.nrows() * a.ncols()) as f64).sqrt()
}

/// Per-point XC grid quantities exported from a converged DFT calculation (read-only).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftXcGridExport {
    pub functional: String,
    pub spin_kind: SpinKind,
    pub n_points: usize,
    pub xc_energy_ha: f64,
    pub nuclear_repulsion_ha: f64,
    pub total_energy_ha: f64,
    pub weights: Vec<f64>,
    pub rho_a: Vec<f64>,
    pub rho_b: Vec<f64>,
    pub gamma_aa: Vec<f64>,
    pub gamma_ab: Vec<f64>,
    pub gamma_bb: Vec<f64>,
    pub tau_a: Vec<f64>,
    pub tau_b: Vec<f64>,
    pub e_xc: Vec<f64>,
}

/// Evaluate and return per-point `(rho, gamma, tau, weight, e_xc)` on the DFT grid from a converged `DftResult`.
pub fn export_dft_xc_grid_samples(
    molecule: &Molecule,
    basis: &BasisSet,
    dft: &DftResult,
    grid_level: GridLevel,
    backend: &dyn ComputeBackend,
) -> Result<DftXcGridExport> {
    let n = basis.n_basis();
    let need_grad = dft.functional.is_gga();
    let is_meta = dft.functional.is_meta_gga();
    let grid = MolecularGrid::build(molecule, grid_level);
    let sph_mats = precompute_sph_mats(basis);
    let pre = PrecomputedGridAo::build(basis, &sph_mats, &grid.points, need_grad)?;

    let polarized = dft.beta_density_matrix.is_some();
    let (da, db) = if let Some(ref b_vec) = dft.beta_density_matrix {
        (
            Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?,
            Matrix64::from_row_major(n, n, b_vec)?,
        )
    } else {
        let p_tot = Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?;
        let half = scale_mat(&p_tot, 0.5);
        (half.clone(), half)
    };

    let mut weights = Vec::new();
    let mut rho_a = Vec::new();
    let mut rho_b = Vec::new();
    let mut gamma_aa = Vec::new();
    let mut gamma_ab = Vec::new();
    let mut gamma_bb = Vec::new();
    let mut tau_a = Vec::new();
    let mut tau_b = Vec::new();
    let mut e_xc = Vec::new();

    for batch in &pre.batches {
        let p = batch.weights.len();
        let t_a = backend.matmul(&batch.phi, &da)?;
        let ra_vec = backend.row_dot(&batch.phi, &t_a)?;
        let (gax_vec, gay_vec, gaz_vec, tau_a_vec) = if need_grad {
            if let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
                let rx = backend.row_dot(gx, &t_a)?;
                let ry = backend.row_dot(gy, &t_a)?;
                let rz = backend.row_dot(gz, &t_a)?;
                let ta_vec = if is_meta {
                    let uax = backend.matmul(gx, &da)?;
                    let uay = backend.matmul(gy, &da)?;
                    let uaz = backend.matmul(gz, &da)?;
                    let txx = backend.row_dot(gx, &uax)?;
                    let tyy = backend.row_dot(gy, &uay)?;
                    let tzz = backend.row_dot(gz, &uaz)?;
                    (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
                } else {
                    vec![0.0; p]
                };
                (rx, ry, rz, ta_vec)
            } else {
                (vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
            }
        } else {
            (vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
        };

        let (rb_vec, gbx_vec, gby_vec, gbz_vec, tau_b_vec) = if polarized {
            let t_b = backend.matmul(&batch.phi, &db)?;
            let rb = backend.row_dot(&batch.phi, &t_b)?;
            if need_grad {
                if let (Some(gx), Some(gy), Some(gz)) = (&batch.gx, &batch.gy, &batch.gz) {
                    let rx = backend.row_dot(gx, &t_b)?;
                    let ry = backend.row_dot(gy, &t_b)?;
                    let rz = backend.row_dot(gz, &t_b)?;
                    let tb_vec = if is_meta {
                        let ubx = backend.matmul(gx, &db)?;
                        let uby = backend.matmul(gy, &db)?;
                        let ubz = backend.matmul(gz, &db)?;
                        let txx = backend.row_dot(gx, &ubx)?;
                        let tyy = backend.row_dot(gy, &uby)?;
                        let tzz = backend.row_dot(gz, &ubz)?;
                        (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
                    } else {
                        vec![0.0; p]
                    };
                    (rb, rx, ry, rz, tb_vec)
                } else {
                    (rb, vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
                }
            } else {
                (rb, vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
            }
        } else {
            (
                ra_vec.clone(),
                gax_vec.clone(),
                gay_vec.clone(),
                gaz_vec.clone(),
                tau_a_vec.clone(),
            )
        };

        for g in 0..p {
            let w = batch.weights[g];
            let ra = ra_vec[g];
            let rb = rb_vec[g];
            let (gaa, gab, gbb) = if need_grad {
                let ga = [2.0 * gax_vec[g], 2.0 * gay_vec[g], 2.0 * gaz_vec[g]];
                let gb = [2.0 * gbx_vec[g], 2.0 * gby_vec[g], 2.0 * gbz_vec[g]];
                (
                    ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2],
                    ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2],
                    gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2],
                )
            } else {
                (0.0, 0.0, 0.0)
            };
            let ta = if is_meta { tau_a_vec[g] } else { 0.0 };
            let tb = if is_meta { tau_b_vec[g] } else { 0.0 };
            let xc = if ra + rb < 1.0e-18 {
                0.0
            } else {
                evaluate_xc_point_meta(dft.functional, ra, rb, gaa, gab, gbb, ta, tb).e_xc
            };
            weights.push(w);
            rho_a.push(ra);
            rho_b.push(rb);
            gamma_aa.push(gaa);
            gamma_ab.push(gab);
            gamma_bb.push(gbb);
            tau_a.push(ta);
            tau_b.push(tb);
            e_xc.push(xc);
        }
    }

    Ok(DftXcGridExport {
        functional: dft.functional.name().to_string(),
        spin_kind: dft.spin_kind,
        n_points: weights.len(),
        xc_energy_ha: dft.xc_energy_ha,
        nuclear_repulsion_ha: dft.nuclear_repulsion_ha,
        total_energy_ha: dft.total_energy_ha,
        weights,
        rho_a,
        rho_b,
        gamma_aa,
        gamma_ab,
        gamma_bb,
        tau_a,
        tau_b,
        e_xc,
    })
}

fn to_row_major(m: &Matrix64) -> Vec<f64> {
    let mut out = Vec::with_capacity(m.nrows() * m.ncols());
    for r in 0..m.nrows() {
        for c in 0..m.ncols() {
            out.push(m.get(r, c));
        }
    }
    out
}
