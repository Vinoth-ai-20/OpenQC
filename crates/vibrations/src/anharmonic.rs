//! Anharmonic vibrational frequencies and zero-point energy via Quartic Force Field
//! (`QFF`) Second-Order Vibrational Perturbation Theory (`VPT2`) along normal modes.

use gradients::NuclearGradient;
use molecule_model::Molecule;
use quantum_types::Result;
use serde::{Deserialize, Serialize};

use crate::{FrequencyResult, molecule_with_coords};

/// Hartree -> cm^-1 conversion factor.
const HA_TO_CM1: f64 = 219_474.631_363_20;
/// 1 amu in electron mass.
const AMU_TO_ME: f64 = 1_822.888_486_209;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnharmonicModeResult {
    pub mode_index: usize,
    pub harmonic_cm1: f64,
    pub anharmonic_cm1: f64,
    pub anharmonic_shift_cm1: f64,
    pub x_ii_cm1: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnharmonicResult {
    pub modes: Vec<AnharmonicModeResult>,
    pub harmonic_zpe_ha: f64,
    pub anharmonic_zpe_ha: f64,
    pub chi_matrix_cm1: Vec<Vec<f64>>,
}

/// Evaluate 1D/2D Quartic Force Field constants along harmonic normal coordinates using
/// 5-point gradient finite differences (`phi_iii`, `phi_iiii`, semi-diagonal `phi_iij`)
/// and compute VPT2 anharmonic fundamental frequencies (`cm^-1`) and ZPE.
pub fn compute_anharmonic_vpt2<F>(
    molecule: &Molecule,
    freq: &FrequencyResult,
    mut eval_grad: F,
) -> Result<AnharmonicResult>
where
    F: FnMut(&Molecule) -> Result<NuclearGradient>,
{
    // Filter real modes (`frequency_cm1 > 10.0`)
    let real_indices: Vec<usize> = freq
        .modes
        .iter()
        .enumerate()
        .filter(|(_, m)| m.frequency_cm1 > 10.0)
        .map(|(i, _)| i)
        .collect();
    let n_modes = real_indices.len();
    let n_atoms = molecule.atoms.len();
    let n_dim = 3 * n_atoms;

    let x0: Vec<f64> = molecule
        .atoms
        .iter()
        .flat_map(|a| a.position_bohr.0)
        .collect();

    // Unit Cartesian mass-weighted normal vector Q_k (in Bohr / sqrt(amu))
    let q_vecs: Vec<Vec<f64>> = real_indices
        .iter()
        .map(|&m_idx| {
            let m = &freq.modes[m_idx];
            let inv_smu = m.reduced_mass_amu.max(1.0e-6).sqrt().recip();
            let mut qv = Vec::with_capacity(n_dim);
            for disp in m.displacement_vectors.iter().take(n_atoms) {
                for &dc in disp {
                    qv.push(dc * inv_smu);
                }
            }
            qv
        })
        .collect();

    // Frequency in atomic units omega_i (Eh): w_cm1 / HA_TO_CM1
    let omega_au: Vec<f64> = real_indices
        .iter()
        .map(|&m_idx| freq.modes[m_idx].frequency_cm1 / HA_TO_CM1)
        .collect();

    // Dimensionless coordinate conversion: Q_i [Bohr*sqrt(amu)] -> q_i = sqrt(omega_i * AMU_TO_ME) * Q_i
    // Note: q_i step size delta_q = 0.30 gives clean 5-point QFF derivatives with minimal truncation error
    let delta_q = 0.30_f64;
    let scale_q: Vec<f64> = omega_au
        .iter()
        .map(|&w| 1.0 / (w * AMU_TO_ME).sqrt())
        .collect();

    let project_grad_onto = |grad: &NuclearGradient, q_dir: &[f64]| -> f64 {
        let mut s = 0.0;
        for a in 0..n_atoms {
            for c in 0..3 {
                s += grad.gradient_ha_per_bohr[a][c] * q_dir[3 * a + c];
            }
        }
        s
    };

    // Evaluate 4 points along each mode: +/-h_i, +/-2 h_i -> extract dE/dq_j at those points!
    // For any dimensionless step h_i = delta_q * scale_q[i], V'(q) in cm^-1 has derivative w.r.t. q_j:
    // dV/dq_j = scale_q[j] * (g . q_vecs[j]) * HA_TO_CM1
    let mut grad_p1 = vec![vec![0.0_f64; n_modes]; n_modes]; // grad_p1[i][j] = dV/dq_j at +dq_i
    let mut grad_m1 = vec![vec![0.0_f64; n_modes]; n_modes]; // at -dq_i
    let mut grad_p2 = vec![0.0_f64; n_modes]; // dV/dq_i at +2*dq_i
    let mut grad_m2 = vec![0.0_f64; n_modes]; // dV/dq_i at -2*dq_i

    let mut displace_along = |i: usize, step_dq: f64| -> Result<Vec<f64>> {
        let mut xi = x0.clone();
        let d_cart = step_dq * scale_q[i];
        for r in 0..n_dim {
            xi[r] += d_cart * q_vecs[i][r];
        }
        let mi = molecule_with_coords(molecule, &xi)?;
        let gi = eval_grad(&mi)?;
        Ok((0..n_modes)
            .map(|j| scale_q[j] * project_grad_onto(&gi, &q_vecs[j]) * HA_TO_CM1)
            .collect())
    };

    let g0_ref = displace_along(0, 0.0)?;
    for i in 0..n_modes {
        grad_p1[i] = displace_along(i, delta_q)?;
        grad_m1[i] = displace_along(i, -delta_q)?;
        let g_p2 = displace_along(i, 2.0 * delta_q)?;
        let g_m2 = displace_along(i, -2.0 * delta_q)?;
        grad_p2[i] = g_p2[i];
        grad_m2[i] = g_m2[i];
    }

    // 5-point FD for derivatives of g_i(q_i) at 0 (including g0_ref residual):
    // 2nd deriv of g is phi_iii; 3rd deriv of g is phi_iiii.
    // Off-diag phi_{iij} = (g_i(+h_j) - 2*g0[i] + g_i(-h_j)) / h^2!
    let mut phi_iii = vec![0.0_f64; n_modes];
    let mut phi_iiii = vec![0.0_f64; n_modes];
    let mut phi_ijj = vec![vec![0.0_f64; n_modes]; n_modes];
    let phi_iijj = vec![vec![0.0_f64; n_modes]; n_modes];

    let h2 = delta_q * delta_q;
    let h3 = h2 * delta_q;
    for i in 0..n_modes {
        phi_iii[i] = (-grad_p2[i] + 16.0 * grad_p1[i][i] - 30.0 * g0_ref[i] + 16.0 * grad_m1[i][i]
            - grad_m2[i])
            / (12.0 * h2);
        phi_iiii[i] =
            (grad_p2[i] - 2.0 * grad_p1[i][i] + 2.0 * grad_m1[i][i] - grad_m2[i]) / (2.0 * h3);
        for j in 0..n_modes {
            if i == j {
                phi_ijj[i][i] = phi_iii[i];
            } else {
                phi_ijj[i][j] = (grad_p1[j][i] - 2.0 * g0_ref[i] + grad_m1[j][i]) / h2;
            }
        }
    }

    // Standard Barone (2005) VPT2 anharmonic constants chi_{ij} (ignoring Coriolis term ~0 for bend/stretch estimate)
    let w_cm: Vec<f64> = real_indices
        .iter()
        .map(|&m_idx| freq.modes[m_idx].frequency_cm1)
        .collect();
    let mut chi = vec![vec![0.0_f64; n_modes]; n_modes];

    for i in 0..n_modes {
        let wi = w_cm[i];
        let mut x_ii = (1.0 / 16.0) * phi_iiii[i] - (5.0 / 48.0) * (phi_iii[i] * phi_iii[i]) / wi;
        // Add coupling to other modes k != i (using deperturbed Fermi threshold |2*wi - wk| > 50 cm^-1)
        for k in 0..n_modes {
            if k == i {
                continue;
            }
            let wk = w_cm[k];
            let res = if (4.0 * wi * wi - wk * wk).abs() > 200.0 * wi {
                wk / (4.0 * wi * wi - wk * wk)
            } else {
                0.0
            };
            let fk = phi_ijj[k][i];
            x_ii -= (1.0 / 16.0) * fk * fk * ((2.0 / wk) + 0.5 * res);
        }
        chi[i][i] = x_ii;

        for j in (i + 1)..n_modes {
            let wj = w_cm[j];
            let mut x_ij = 0.25 * phi_iijj[i][j]
                - 0.25 * (phi_iii[i] * phi_ijj[i][j] / wi + phi_iii[j] * phi_ijj[j][i] / wj);
            // Deperturbed cross cubic contribution from pairs
            let denom = (wi + wj) * (wi - wj).abs().max(25.0);
            if denom > 1.0 {
                let d_plus = wi + wj;
                let term = 0.5
                    * (phi_ijj[i][j] * phi_ijj[i][j] * wi
                        / (4.0 * wj * wj - wi * wi).abs().max(50.0 * wj)
                        + phi_ijj[j][i] * phi_ijj[j][i] * wj
                            / (4.0 * wi * wi - wj * wj).abs().max(50.0 * wi));
                let _ = d_plus;
                x_ij -= 0.125 * term;
            }
            chi[i][j] = x_ij;
            chi[j][i] = x_ij;
        }
    }

    let mut modes_out = Vec::with_capacity(n_modes);
    let mut harm_zpe_cm1 = 0.0;
    let mut anharm_zpe_cm1 = 0.0;
    for i in 0..n_modes {
        let mut sum_cross = 0.0;
        let mut g0 = 0.0;
        for (j, &chi_ij) in chi[i].iter().enumerate().take(n_modes) {
            if j != i {
                sum_cross += chi_ij;
                g0 += 0.25 * chi_ij;
            }
        }
        let shift = 2.0 * chi[i][i] + 0.5 * sum_cross;
        let nu = w_cm[i] + shift;
        harm_zpe_cm1 += 0.5 * w_cm[i];
        anharm_zpe_cm1 += 0.5 * w_cm[i] + 0.25 * chi[i][i] + 0.5 * g0;
        modes_out.push(AnharmonicModeResult {
            mode_index: freq.modes[real_indices[i]].mode_index,
            harmonic_cm1: w_cm[i],
            anharmonic_cm1: nu,
            anharmonic_shift_cm1: shift,
            x_ii_cm1: chi[i][i],
        });
    }

    Ok(AnharmonicResult {
        modes: modes_out,
        harmonic_zpe_ha: harm_zpe_cm1 / HA_TO_CM1,
        anharmonic_zpe_ha: anharm_zpe_cm1 / HA_TO_CM1,
        chi_matrix_cm1: chi,
    })
}
