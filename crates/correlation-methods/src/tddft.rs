//! Closed-shell singlet Time-Dependent DFT (`TD-DFT`) in both Tamm-Dancoff (`TDA`)
//! and full Casida (`RPA`) formulations using adiabatic $f_{\text{xc}}$ quadrature.

use basis_sets::BasisSet;
use compute_backend::ComputeBackend;
use dft_core::{DftResult, GridLevel, build_fxc_grid_data, build_singlet_fxc_matrix};
use linear_algebra::Matrix64;
use molecular_integrals::{
    compute_eri_tensor, compute_eri_tensor_omega, compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::HARTREE_TO_EV;
use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

use crate::{CisResult, CisState, slice_mo_block, transform_1e_ov, transform_eri_two_pairs};

/// TD-DFT approximation level.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum TddftMode {
    /// Tamm-Dancoff Approximation ($A X = \omega X$).
    Tda,
    /// Full Casida RPA equations ($\begin{pmatrix}A & B \\ B & A\end{pmatrix}\begin{pmatrix}X \\ Y\end{pmatrix} = \omega \begin{pmatrix}X \\ -Y\end{pmatrix}$).
    #[default]
    FullRpa,
}

/// Compute lowest `n_states` singlet TD-DFT vertical excitation energies and oscillator strengths
/// on top of a converged closed-shell RKS wavefunction.
pub fn run_tddft(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    rks: &DftResult,
    grid_level: GridLevel,
    mode: TddftMode,
    n_states: usize,
) -> Result<CisResult> {
    if rks.beta_density_matrix.is_some() {
        return Err(EngineError::UnsupportedFeature(
            "open-shell UTDDFT is not supported yet; use closed-shell singlet TD-DFT".into(),
        ));
    }

    let n_basis = rks.n_basis;
    let n_indep = rks.n_independent;
    let n_occ = rks.n_alpha;
    let n_virt = n_indep.saturating_sub(n_occ);
    let n_ov = n_occ * n_virt;
    if n_ov == 0 || n_states == 0 {
        return Err(EngineError::InvalidGeometry(
            "TD-DFT requires at least one occupied and one virtual orbital".into(),
        ));
    }

    let n_roots = n_states.min(n_ov);
    let c_occ = slice_mo_block(&rks.alpha_mo_coefficients, n_basis, n_indep, 0, n_occ);
    let c_virt = slice_mo_block(&rks.alpha_mo_coefficients, n_basis, n_indep, n_occ, n_indep);
    let p_tot = Matrix64::from_row_major(n_basis, n_basis, &rks.alpha_density_matrix)?;

    // 1. Precompute adiabatic f_xc on molecular grid and assemble K^xc_{ia, jb}
    let (grid, fxc_data) = build_fxc_grid_data(molecule, basis, grid_level, rks.functional, &p_tot);
    let k_xc = build_singlet_fxc_matrix(basis, &grid, &fxc_data, &c_occ, &c_virt, n_occ, n_virt);

    // 2. AO->MO 2e integrals (ia|jb) and (when c_X != 0 or RSH) exchange blocks
    let cx = rks.functional.hf_exchange_fraction();
    let rsh = rks.functional.rsh_params();
    let ao_eri = compute_eri_tensor(basis)?;
    let mo_iajb = transform_eri_two_pairs(
        &ao_eri, n_basis, &c_occ, n_occ, &c_virt, n_virt, &c_occ, n_occ, &c_virt, n_virt,
    );
    let mo_ijab = if cx.abs() > 0.0 {
        Some(transform_eri_two_pairs(
            &ao_eri, n_basis, &c_occ, n_occ, &c_occ, n_occ, &c_virt, n_virt, &c_virt, n_virt,
        ))
    } else {
        None
    };
    let (lr_delta, mo_ijab_lr, mo_iajb_lr) = match rsh {
        Some((omega, cx_sr, cx_lr)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
            let ao_lr = compute_eri_tensor_omega(basis, Some(omega))?;
            (
                cx_lr - cx_sr,
                Some(transform_eri_two_pairs(
                    &ao_lr, n_basis, &c_occ, n_occ, &c_occ, n_occ, &c_virt, n_virt, &c_virt, n_virt,
                )),
                Some(transform_eri_two_pairs(
                    &ao_lr, n_basis, &c_occ, n_occ, &c_virt, n_virt, &c_occ, n_occ, &c_virt, n_virt,
                )),
            )
        }
        _ => (0.0, None, None),
    };

    let eps = &rks.alpha_orbital_energies_ha;
    let mut a_mat = Matrix64::zeros(n_ov, n_ov);
    let mut b_mat = Matrix64::zeros(n_ov, n_ov);

    for i in 0..n_occ {
        for a in 0..n_virt {
            let row = i * n_virt + a;
            for j in 0..n_occ {
                for b in 0..n_virt {
                    let col = j * n_virt + b;
                    let diag = if row == col {
                        eps[n_occ + a] - eps[i]
                    } else {
                        0.0
                    };
                    let iajb = mo_iajb[((i * n_virt + a) * n_occ + j) * n_virt + b];
                    let fxc_val = k_xc.get(row, col);
                    let ex_a_sr = if let Some(ref ijab_buf) = mo_ijab {
                        cx * ijab_buf[((i * n_occ + j) * n_virt + a) * n_virt + b]
                    } else {
                        0.0
                    };
                    let ex_a_lr = if let Some(ref ijab_lr_buf) = mo_ijab_lr {
                        lr_delta * ijab_lr_buf[((i * n_occ + j) * n_virt + a) * n_virt + b]
                    } else {
                        0.0
                    };
                    a_mat.set(row, col, diag + 2.0 * iajb - ex_a_sr - ex_a_lr + fxc_val);

                    if mode == TddftMode::FullRpa {
                        let ibja = mo_iajb[((i * n_virt + b) * n_occ + j) * n_virt + a];
                        let ex_b_lr = if let Some(ref iajb_lr_buf) = mo_iajb_lr {
                            lr_delta * iajb_lr_buf[((i * n_virt + b) * n_occ + j) * n_virt + a]
                        } else {
                            0.0
                        };
                        b_mat.set(row, col, 2.0 * iajb - cx * ibja - ex_b_lr + fxc_val);
                    }
                }
            }
        }
    }

    // Solve TDA or Casida RPA
    let (evals, transition_xpy): (Vec<f64>, Vec<Vec<f64>>) = match mode {
        TddftMode::Tda => {
            let eig = backend.symmetric_eigh(&a_mat)?;
            (
                eig.eigenvalues[..n_roots].to_vec(),
                (0..n_roots)
                    .map(|k| (0..n_ov).map(|r| eig.eigenvectors.get(r, k)).collect())
                    .collect(),
            )
        }
        TddftMode::FullRpa => {
            // (A - B) and (A + B)
            let mut amb = Matrix64::zeros(n_ov, n_ov);
            let mut apb = Matrix64::zeros(n_ov, n_ov);
            for r in 0..n_ov {
                for c in 0..n_ov {
                    let av = a_mat.get(r, c);
                    let bv = b_mat.get(r, c);
                    amb.set(r, c, av - bv);
                    apb.set(r, c, av + bv);
                }
            }

            let eig_m = backend.symmetric_eigh(&amb)?;
            for &ev in &eig_m.eigenvalues {
                if ev <= 1.0e-10 {
                    return Err(EngineError::Numerical(format!(
                        "(A - B) is not positive definite (min eigenvalue {ev:.3e}); cannot solve Casida RPA"
                    )));
                }
            }
            // M^{1/2} = V diag(sqrt(ev)) V^T
            let mut sqrt_m = Matrix64::zeros(n_ov, n_ov);
            for r in 0..n_ov {
                for c in 0..=r {
                    let mut acc = 0.0;
                    for k in 0..n_ov {
                        acc += eig_m.eigenvectors.get(r, k)
                            * eig_m.eigenvalues[k].sqrt()
                            * eig_m.eigenvectors.get(c, k);
                    }
                    sqrt_m.set(r, c, acc);
                    sqrt_m.set(c, r, acc);
                }
            }

            let w_casida = backend.matmul(&sqrt_m, &apb)?.matmul(&sqrt_m)?;
            let eig_w = backend.symmetric_eigh(&w_casida)?;

            let mut omegas = Vec::with_capacity(n_roots);
            let mut x_plus_y_vecs = Vec::with_capacity(n_roots);
            for k in 0..n_roots {
                let omega2 = eig_w.eigenvalues[k].max(0.0);
                let omega = omega2.sqrt();
                omegas.push(omega);
                // X + Y = omega^{-1/2} * M^{1/2} * Z_k
                let inv_sqrt_w = if omega > 1.0e-10 {
                    1.0 / omega.sqrt()
                } else {
                    0.0
                };
                let mut xpy = vec![0.0; n_ov];
                for (r, out_r) in xpy.iter_mut().enumerate() {
                    let mut acc = 0.0;
                    for c in 0..n_ov {
                        acc += sqrt_m.get(r, c) * eig_w.eigenvectors.get(c, k);
                    }
                    *out_r = inv_sqrt_w * acc;
                }
                x_plus_y_vecs.push(xpy);
            }
            (omegas, x_plus_y_vecs)
        }
    };

    let ints_1e = compute_one_electron_integrals(molecule, basis)?;
    let dx_mo = transform_1e_ov(&ints_1e.dipole_x, &c_occ, n_basis, n_occ, &c_virt, n_virt);
    let dy_mo = transform_1e_ov(&ints_1e.dipole_y, &c_occ, n_basis, n_occ, &c_virt, n_virt);
    let dz_mo = transform_1e_ov(&ints_1e.dipole_z, &c_occ, n_basis, n_occ, &c_virt, n_virt);

    let mut states = Vec::with_capacity(n_roots);
    for (root_idx, (&d_e, vec_xpy)) in evals.iter().zip(transition_xpy.iter()).enumerate() {
        let mut mu_x = 0.0;
        let mut mu_y = 0.0;
        let mut mu_z = 0.0;
        let mut transitions: Vec<(usize, usize, f64)> = Vec::new();
        for i in 0..n_occ {
            for a in 0..n_virt {
                let k = i * n_virt + a;
                let coeff = vec_xpy[k];
                mu_x += coeff * dx_mo[k];
                mu_y += coeff * dy_mo[k];
                mu_z += coeff * dz_mo[k];
                if coeff.abs() >= 0.1 {
                    transitions.push((i + 1, n_occ + a + 1, coeff));
                }
            }
        }
        transitions.sort_by(|x, y| {
            y.2.abs()
                .partial_cmp(&x.2.abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let s2 = std::f64::consts::SQRT_2;
        let t_dip = [-s2 * mu_x, -s2 * mu_y, -s2 * mu_z];
        let dip_sq = t_dip[0] * t_dip[0] + t_dip[1] * t_dip[1] + t_dip[2] * t_dip[2];
        let osc = (2.0 / 3.0) * d_e.max(0.0) * dip_sq;

        states.push(CisState {
            state_index: root_idx + 1,
            excitation_energy_ha: d_e,
            excitation_energy_ev: d_e * HARTREE_TO_EV,
            total_energy_ha: rks.total_energy_ha + d_e,
            oscillator_strength: osc,
            transition_dipole_au: t_dip,
            dominant_transitions: transitions,
        });
    }

    Ok(CisResult {
        ground_state_energy_ha: rks.total_energy_ha,
        n_occ,
        n_virt,
        states,
    })
}
