//! Raman scattering activities and depolarization ratios via normal-mode
//! polarizability derivatives ($\partial\alpha_{ij}/\partial Q_k$).

use molecule_model::Molecule;
use quantum_types::constants::BOHR_TO_ANGSTROM;
use quantum_types::Result;
use serde::{Deserialize, Serialize};

use crate::{FrequencyResult, molecule_with_coords};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RamanModeResult {
    pub mode_index: usize,
    pub frequency_cm1: f64,
    pub raman_activity_a4_per_amu: f64,
    pub depolarization_ratio_p: f64,
    pub depolarization_ratio_u: f64,
    pub isotropic_deriv_a2_per_sqrt_amu: f64,
    pub anisotropy_sq_a4_per_amu: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RamanResult {
    pub static_polarizability_au: [f64; 9],
    pub isotropic_polarizability_au: f64,
    pub modes: Vec<RamanModeResult>,
}

/// Compute Raman scattering activities ($S_k$ in $\text{\AA}^4/\text{amu}$) and depolarization
/// ratios using central finite differences of a static polarizability evaluator along each
/// vibrational normal mode.
pub fn compute_raman_spectrum<F>(
    molecule: &Molecule,
    freq: &FrequencyResult,
    step_mw: f64,
    mut eval_polarizability_au: F,
) -> Result<RamanResult>
where
    F: FnMut(&Molecule) -> Result<[f64; 9]>,
{
    let alpha0 = eval_polarizability_au(molecule)?;
    let iso0 = (alpha0[0] + alpha0[4] + alpha0[8]) / 3.0;

    let n_atoms = molecule.atoms.len();
    let x0: Vec<f64> = molecule
        .atoms
        .iter()
        .flat_map(|a| a.position_bohr.0)
        .collect();
    let h = step_mw.max(1.0e-3);
    let b2_to_a2 = BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM;

    let mut modes_out = Vec::with_capacity(freq.modes.len());
    for mode in &freq.modes {
        if mode.frequency_cm1 <= 1.0e-2 {
            modes_out.push(RamanModeResult {
                mode_index: mode.mode_index,
                frequency_cm1: mode.frequency_cm1,
                raman_activity_a4_per_amu: 0.0,
                depolarization_ratio_p: 0.0,
                depolarization_ratio_u: 0.0,
                isotropic_deriv_a2_per_sqrt_amu: 0.0,
                anisotropy_sq_a4_per_amu: 0.0,
            });
            continue;
        }
        // Mass-weighted normal step in Cartesian Bohr: dx_a = d_vec_a / sqrt(mu_k)
        let inv_sqrt_mu = mode.reduced_mass_amu.max(1.0e-6).sqrt().recip();
        let mut xp = x0.clone();
        let mut xm = x0.clone();
        for a in 0..n_atoms {
            for q in 0..3 {
                let d_ac = mode.displacement_vectors[a][q] * inv_sqrt_mu;
                xp[3 * a + q] += h * d_ac;
                xm[3 * a + q] -= h * d_ac;
            }
        }
        let mp = molecule_with_coords(molecule, &xp)?;
        let mm = molecule_with_coords(molecule, &xm)?;
        let ap = eval_polarizability_au(&mp)?;
        let am = eval_polarizability_au(&mm)?;

        let mut dp = [0.0_f64; 9];
        for idx in 0..9 {
            dp[idx] = ((ap[idx] - am[idx]) / (2.0 * h)) * b2_to_a2;
        }
        let alpha_iso = (dp[0] + dp[4] + dp[8]) / 3.0;
        let d_xx_yy = dp[0] - dp[4];
        let d_yy_zz = dp[4] - dp[8];
        let d_zz_xx = dp[8] - dp[0];
        let d_xy = 0.5 * (dp[1] + dp[3]);
        let d_xz = 0.5 * (dp[2] + dp[6]);
        let d_yz = 0.5 * (dp[5] + dp[7]);

        let gamma2 = 0.5
            * (d_xx_yy * d_xx_yy
                + d_yy_zz * d_yy_zz
                + d_zz_xx * d_zz_xx
                + 6.0 * (d_xy * d_xy + d_xz * d_xz + d_yz * d_yz));

        let activity = 45.0 * alpha_iso * alpha_iso + 7.0 * gamma2;
        let depol_p = if 45.0 * alpha_iso * alpha_iso + 4.0 * gamma2 > 1.0e-18 {
            (3.0 * gamma2) / (45.0 * alpha_iso * alpha_iso + 4.0 * gamma2)
        } else {
            0.0
        };
        let depol_u = if activity > 1.0e-18 {
            (6.0 * gamma2) / activity
        } else {
            0.0
        };

        modes_out.push(RamanModeResult {
            mode_index: mode.mode_index,
            frequency_cm1: mode.frequency_cm1,
            raman_activity_a4_per_amu: activity,
            depolarization_ratio_p: depol_p,
            depolarization_ratio_u: depol_u,
            isotropic_deriv_a2_per_sqrt_amu: alpha_iso,
            anisotropy_sq_a4_per_amu: gamma2,
        });
    }

    Ok(RamanResult {
        static_polarizability_au: alpha0,
        isotropic_polarizability_au: iso0,
        modes: modes_out,
    })
}
