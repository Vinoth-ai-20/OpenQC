//! Analytical nuclear energy gradients $\partial E / \partial \mathbf{R}_A$
//! for RHF, UHF, RKS, and UKS wavefunctions.

use basis_sets::BasisSet;
use correlation_methods::compute_rmp2_gradient_tensors;
use dft_core::{DftResult, GridLevel, MolecularGrid, xc_gradient_contraction};
use linear_algebra::Matrix64;
use molecular_integrals::{
    SchwarzMatrix, build_jk_direct, compute_one_electron_integrals, nuclear_repulsion_gradient,
    one_electron_gradient_contraction, two_electron_gradient_contraction,
    two_electron_gradient_contraction_rsh, two_electron_gradient_contraction_with_2pdm,
};
use molecule_model::Molecule;
use quantum_types::Result;
use scf_core::{RhfResult, RohfResult, UhfResult};
use serde::{Deserialize, Serialize};

/// Nuclear gradient vector in Hartrees per Bohr ($E_h / a_0$) and summary norms.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NuclearGradient {
    /// Cartesian gradient per atom `[[gx, gy, gz]; n_atoms]` in $E_h / a_0$.
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
    pub max_abs_component: f64,
    pub rms_component: f64,
}

impl NuclearGradient {
    /// Construct from per-atom gradient vectors and compute summary norms.
    #[must_use]
    pub fn from_atom_grads(gradient_ha_per_bohr: Vec<[f64; 3]>) -> Self {
        let mut max_abs = 0.0_f64;
        let mut sum_sq = 0.0_f64;
        let n_comp = (gradient_ha_per_bohr.len() * 3).max(1) as f64;
        for g in &gradient_ha_per_bohr {
            for &v in g {
                max_abs = max_abs.max(v.abs());
                sum_sq += v * v;
            }
        }
        Self {
            gradient_ha_per_bohr,
            max_abs_component: max_abs,
            rms_component: (sum_sq / n_comp).sqrt(),
        }
    }
}

/// Build energy-weighted density matrix $W = \sum_i n_i \varepsilon_i \mathbf{c}_i \mathbf{c}_i^T$.
fn build_energy_weighted_density(
    n_basis: usize,
    n_indep: usize,
    mo_row_major: &[f64],
    eps: &[f64],
    n_occ: usize,
    occupation: f64,
) -> Result<Matrix64> {
    let mut w = Matrix64::zeros(n_basis, n_basis);
    for mu in 0..n_basis {
        for nu in 0..=mu {
            let mut acc = 0.0;
            for i in 0..n_occ {
                acc += occupation
                    * eps[i]
                    * mo_row_major[mu * n_indep + i]
                    * mo_row_major[nu * n_indep + i];
            }
            w.set(mu, nu, acc);
            w.set(nu, mu, acc);
        }
    }
    Ok(w)
}

/// Compute exact analytical nuclear gradient for converged RHF.
pub fn rhf_gradient(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    quantum_types::stage_timers::inc_gradient_evaluations(1);
    let n = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;

    let (p_tot, p_half, w) = {
        let _g1 =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::Gradient1e);
        let p_tot = Matrix64::from_row_major(n, n, &rhf.density_matrix)?;
        let p_half = scale_matrix(&p_tot, 0.5)?;
        let w = build_energy_weighted_density(
            n,
            n_indep,
            &rhf.mo_coefficients,
            &rhf.orbital_energies_ha,
            n_occ,
            2.0,
        )?;
        (p_tot, p_half, w)
    };

    let schwarz = SchwarzMatrix::compute(basis)?;
    let g_nn = nuclear_repulsion_gradient(molecule);
    let g_1e = {
        let _g1 =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::Gradient1e);
        one_electron_gradient_contraction(molecule, basis, &p_tot, &w)?
    };
    let g_2e = {
        let _g2 = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::Gradient2e,
        );
        two_electron_gradient_contraction(
            molecule.atoms.len(),
            basis,
            &schwarz,
            &p_half,
            &p_half,
            1.0,
            eri_threshold,
        )?
    };

    Ok(combine_grads(&[&g_nn, &g_1e, &g_2e]))
}

/// Compute exact analytical nuclear gradient for converged UHF.
pub fn uhf_gradient(
    molecule: &Molecule,
    basis: &BasisSet,
    uhf: &UhfResult,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    let n = uhf.n_basis;
    let n_indep = uhf.n_independent;

    let pa = Matrix64::from_row_major(n, n, &uhf.alpha_density_matrix)?;
    let pb = Matrix64::from_row_major(n, n, &uhf.beta_density_matrix)?;
    let p_tot = add_matrices(&pa, &pb)?;

    let wa = build_energy_weighted_density(
        n,
        n_indep,
        &uhf.alpha_mo_coefficients,
        &uhf.alpha_orbital_energies_ha,
        uhf.n_alpha,
        1.0,
    )?;
    let wb = build_energy_weighted_density(
        n,
        n_indep,
        &uhf.beta_mo_coefficients,
        &uhf.beta_orbital_energies_ha,
        uhf.n_beta,
        1.0,
    )?;
    let w = add_matrices(&wa, &wb)?;

    let schwarz = SchwarzMatrix::compute(basis)?;
    let g_nn = nuclear_repulsion_gradient(molecule);
    let g_1e = one_electron_gradient_contraction(molecule, basis, &p_tot, &w)?;
    let g_2e = two_electron_gradient_contraction(
        molecule.atoms.len(),
        basis,
        &schwarz,
        &pa,
        &pb,
        1.0,
        eri_threshold,
    )?;

    Ok(combine_grads(&[&g_nn, &g_1e, &g_2e]))
}

/// Compute exact analytical nuclear gradient for converged ROHF.
/// Uses the AO-basis Pulay energy-weighted density $W = P_\alpha F_\alpha P_\alpha + P_\beta F_\beta P_\beta$.
pub fn rohf_gradient(
    molecule: &Molecule,
    basis: &BasisSet,
    rohf: &RohfResult,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    let n = rohf.n_basis;
    let pa = Matrix64::from_row_major(n, n, &rohf.alpha_density_matrix)?;
    let pb = Matrix64::from_row_major(n, n, &rohf.beta_density_matrix)?;
    let p_tot = add_matrices(&pa, &pb)?;

    let schwarz = SchwarzMatrix::compute(basis)?;
    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let (j_tot, k_a) = build_jk_direct(basis, &schwarz, &p_tot, eri_threshold)?;
    let (_, k_b) = build_jk_direct(basis, &schwarz, &pb, eri_threshold)?;
    let (_, k_a_spin) = build_jk_direct(basis, &schwarz, &pa, eri_threshold)?;
    let _ = k_a;

    let mut fa = Matrix64::zeros(n, n);
    let mut fb = Matrix64::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            let h_j = one_e.core_hamiltonian.get(r, c) + j_tot.get(r, c);
            fa.set(r, c, h_j - k_a_spin.get(r, c));
            fb.set(r, c, h_j - k_b.get(r, c));
        }
    }
    let wa = pa.matmul(&fa)?.matmul(&pa)?;
    let wb = pb.matmul(&fb)?.matmul(&pb)?;
    let w = add_matrices(&wa, &wb)?;

    let g_nn = nuclear_repulsion_gradient(molecule);
    let g_1e = one_electron_gradient_contraction(molecule, basis, &p_tot, &w)?;
    let g_2e = two_electron_gradient_contraction(
        molecule.atoms.len(),
        basis,
        &schwarz,
        &pa,
        &pb,
        1.0,
        eri_threshold,
    )?;

    Ok(combine_grads(&[&g_nn, &g_1e, &g_2e]))
}

/// Compute exact analytical nuclear gradient for converged Kohn-Sham DFT (`RKS` or `UKS`).
pub fn dft_gradient(
    molecule: &Molecule,
    basis: &BasisSet,
    dft: &DftResult,
    grid_level: GridLevel,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    let schwarz = SchwarzMatrix::compute(basis)?;
    let grid = {
        let _g =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::DftGridBuild);
        MolecularGrid::build(molecule, grid_level)
    };
    dft_gradient_with_artifacts(molecule, basis, dft, &grid, &schwarz, eri_threshold)
}

/// Compute exact analytical nuclear gradient for converged Kohn-Sham DFT (`RKS` or `UKS`),
/// reusing the molecular grid and Schwarz screening matrix from SCF.
pub fn dft_gradient_with_artifacts(
    molecule: &Molecule,
    basis: &BasisSet,
    dft: &DftResult,
    grid: &MolecularGrid,
    schwarz: &SchwarzMatrix,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    quantum_types::stage_timers::inc_gradient_evaluations(1);
    let n = dft.n_basis;
    let n_indep = dft.n_independent;
    let cx = dft.functional.hf_exchange_fraction();

    let g_nn = nuclear_repulsion_gradient(molecule);

    if let (Some(beta_dens), Some(beta_mo), Some(beta_eps)) = (
        &dft.beta_density_matrix,
        &dft.beta_mo_coefficients,
        &dft.beta_orbital_energies_ha,
    ) {
        let pa = Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?;
        let pb = Matrix64::from_row_major(n, n, beta_dens)?;
        let p_tot = add_matrices(&pa, &pb)?;
        let wa = build_energy_weighted_density(
            n,
            n_indep,
            &dft.alpha_mo_coefficients,
            &dft.alpha_orbital_energies_ha,
            dft.n_alpha,
            1.0,
        )?;
        let wb = build_energy_weighted_density(n, n_indep, beta_mo, beta_eps, dft.n_beta, 1.0)?;
        let w = add_matrices(&wa, &wb)?;

        let g_1e = {
            let _g1 =
                quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::Gradient1e);
            one_electron_gradient_contraction(molecule, basis, &p_tot, &w)?
        };
        let g_2e = {
            let _g2 = quantum_types::stage_timers::parallel_scope(
                quantum_types::stage_timers::Stage::Gradient2e,
            );
            let hb = quantum_types::heartbeat::StageHeartbeat::start(
                "Gradient 2e",
                None,
                &format!("{} atoms", molecule.atoms.len()),
            );
            let res = if let Some((omega, cx_sr, cx_lr)) = dft.functional.rsh_params() {
                two_electron_gradient_contraction_rsh(
                    molecule.atoms.len(),
                    basis,
                    schwarz,
                    &pa,
                    &pb,
                    cx_sr,
                    cx_lr,
                    omega,
                    eri_threshold,
                )?
            } else {
                two_electron_gradient_contraction(
                    molecule.atoms.len(),
                    basis,
                    schwarz,
                    &pa,
                    &pb,
                    cx,
                    eri_threshold,
                )?
            };
            hb.finish("");
            res
        };
        let g_xc = {
            let _gxc = quantum_types::stage_timers::parallel_scope(
                quantum_types::stage_timers::Stage::GradientXc,
            );
            let hb = quantum_types::heartbeat::StageHeartbeat::start(
                "Gradient XC",
                None,
                &format!("{} points", grid.points.len()),
            );
            let res =
                xc_gradient_contraction(molecule, basis, grid, dft.functional, &pa, Some(&pb));
            hb.finish("");
            res
        };
        Ok(combine_grads(&[&g_nn, &g_1e, &g_2e, &g_xc]))
    } else {
        let p_tot = Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?;
        let p_half = scale_matrix(&p_tot, 0.5)?;
        let w = build_energy_weighted_density(
            n,
            n_indep,
            &dft.alpha_mo_coefficients,
            &dft.alpha_orbital_energies_ha,
            dft.n_alpha,
            2.0,
        )?;

        let g_1e = {
            let _g1 =
                quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::Gradient1e);
            one_electron_gradient_contraction(molecule, basis, &p_tot, &w)?
        };
        let g_2e = {
            let _g2 = quantum_types::stage_timers::parallel_scope(
                quantum_types::stage_timers::Stage::Gradient2e,
            );
            let hb = quantum_types::heartbeat::StageHeartbeat::start(
                "Gradient 2e",
                None,
                &format!("{} atoms", molecule.atoms.len()),
            );
            let res = if let Some((omega, cx_sr, cx_lr)) = dft.functional.rsh_params() {
                two_electron_gradient_contraction_rsh(
                    molecule.atoms.len(),
                    basis,
                    schwarz,
                    &p_half,
                    &p_half,
                    cx_sr,
                    cx_lr,
                    omega,
                    eri_threshold,
                )?
            } else {
                two_electron_gradient_contraction(
                    molecule.atoms.len(),
                    basis,
                    schwarz,
                    &p_half,
                    &p_half,
                    cx,
                    eri_threshold,
                )?
            };
            hb.finish("");
            res
        };
        let g_xc = {
            let _gxc = quantum_types::stage_timers::parallel_scope(
                quantum_types::stage_timers::Stage::GradientXc,
            );
            let hb = quantum_types::heartbeat::StageHeartbeat::start(
                "Gradient XC",
                None,
                &format!("{} points", grid.points.len()),
            );
            let res = xc_gradient_contraction(molecule, basis, grid, dft.functional, &p_half, None);
            hb.finish("");
            res
        };
        Ok(combine_grads(&[&g_nn, &g_1e, &g_2e, &g_xc]))
    }
}

/// Compute exact analytical nuclear gradient for closed-shell RHF-MP2.
pub fn rmp2_gradient(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    eri_threshold: f64,
) -> Result<NuclearGradient> {
    let mp2_tensors = compute_rmp2_gradient_tensors(basis, rhf)?;
    let n = rhf.n_basis;
    let p_hf = Matrix64::from_row_major(n, n, &rhf.density_matrix)?;
    let p_half_hf = scale_matrix(&p_hf, 0.5)?;

    let schwarz = SchwarzMatrix::compute(basis)?;
    let g_nn = nuclear_repulsion_gradient(molecule);
    let g_1e = one_electron_gradient_contraction(
        molecule,
        basis,
        &mp2_tensors.p_total_ao,
        &mp2_tensors.w_total_ao,
    )?;
    let g_2e = two_electron_gradient_contraction_with_2pdm(
        molecule.atoms.len(),
        basis,
        &schwarz,
        &p_half_hf,
        &p_half_hf,
        1.0,
        Some(&mp2_tensors.corr_2pdm_ao),
        eri_threshold,
    )?;

    Ok(combine_grads(&[&g_nn, &g_1e, &g_2e]))
}

fn scale_matrix(m: &Matrix64, factor: f64) -> Result<Matrix64> {
    let (nr, nc) = (m.nrows(), m.ncols());
    let mut out = Matrix64::zeros(nr, nc);
    for r in 0..nr {
        for c in 0..nc {
            out.set(r, c, factor * m.get(r, c));
        }
    }
    Ok(out)
}

fn add_matrices(a: &Matrix64, b: &Matrix64) -> Result<Matrix64> {
    let (nr, nc) = (a.nrows(), a.ncols());
    let mut out = Matrix64::zeros(nr, nc);
    for r in 0..nr {
        for c in 0..nc {
            out.set(r, c, a.get(r, c) + b.get(r, c));
        }
    }
    Ok(out)
}

fn combine_grads(parts: &[&[[f64; 3]]]) -> NuclearGradient {
    let n = parts[0].len();
    let mut tot = vec![[0.0; 3]; n];
    for part in parts {
        for i in 0..n {
            tot[i][0] += part[i][0];
            tot[i][1] += part[i][1];
            tot[i][2] += part[i][2];
        }
    }
    NuclearGradient::from_atom_grads(tot)
}
