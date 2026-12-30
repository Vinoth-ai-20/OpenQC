//! Chai & Head-Gordon (2008) damped atom-pairwise dispersion term for `wB97X-D` (`-CHG`).
//!
//! Primary references:
//! - S. Grimme, *J. Comput. Chem.* **27**, 1787–1799 (2006) — Table 1 (`C6`, `R0`, `Z = 1..54`).
//! - J.-D. Chai and M. Head-Gordon, *Phys. Chem. Chem. Phys.* **10**, 6615–6620 (2008) —
//!   `wB97X-D` damping parameters `s6 = 1.0`, `a = 6.0`, exponent `12`, geometric-mean `C6_ij`,
//!   additive `R_r = R0_i + R0_j` (where `R0` already includes Grimme's `1.1` scaling factor).
//!
//! The `Z = 1..54` table below was cross-checked programmatically with zero discrepancies against
//! two independent open-source implementations:
//! - Psi4 (`psi4/src/psi4/libdisp/dispersion_defines.h`, `LGPL-3.0`)
//! - NWChem (`src/nwdft/xc/xc_vdw_init.F`, `ECL-2.0`)
//!
//! Ghost atoms (`Z == 0`) are ignored. Elements with `Z > 54` return
//! [`EngineError::UnsupportedFeature`].

use quantum_types::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, EngineError, Result};

/// Conversion factor from `J nm^6 mol^-1` to `Eh bohr^6` (`CODATA 2018`, `1 Eh = 2625499.6394798254 J/mol`).
pub const J_NM6_MOL_TO_AU: f64 = 1.0 / 2_625_499.639_479_825_4
    * (10.0 / BOHR_TO_ANGSTROM)
    * (10.0 / BOHR_TO_ANGSTROM)
    * (10.0 / BOHR_TO_ANGSTROM)
    * (10.0 / BOHR_TO_ANGSTROM)
    * (10.0 / BOHR_TO_ANGSTROM)
    * (10.0 / BOHR_TO_ANGSTROM);

/// Global scaling factor `s6` for `wB97X-D` (Chai & Head-Gordon 2008).
pub const WB97XD_S6: f64 = 1.0;

/// Damping steepness parameter `a` for `wB97X-D` (Chai & Head-Gordon 2008).
pub const WB97XD_A: f64 = 6.0;

/// Grimme (2006) Table 1 `C6` coefficients in `J nm^6 mol^-1` for `Z = 1..=54` (index `Z - 1`).
pub const GRIMME_D2_C6_JNM6: [f64; 54] = [
    // H - Ne (Z = 1..10)
    0.14, 0.08, 1.61, 1.61, 3.13, 1.75, 1.23, 0.70, 0.75, 0.63, // Na - Ar (Z = 11..18)
    5.71, 5.71, 10.79, 9.23, 7.84, 5.57, 5.07, 4.61, // K - Zn (Z = 19..30)
    10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80,
    // Ga - Kr (Z = 31..36)
    16.99, 17.10, 16.37, 12.64, 12.47, 12.01, // Rb - Cd (Z = 37..48)
    24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67,
    // In - Xe (Z = 49..54)
    37.32, 38.71, 38.44, 31.74, 31.50, 29.99,
];

/// Grimme (2006) Table 1 scaled van der Waals radii `R0 = 1.1 * r_at` in Å for `Z = 1..=54` (index `Z - 1`).
pub const GRIMME_D2_R0_SCALED_ANG: [f64; 54] = [
    // H - Ne (Z = 1..10)
    1.001, 1.012, 0.825, 1.408, 1.485, 1.452, 1.397, 1.342, 1.287, 1.243,
    // Na - Ar (Z = 11..18)
    1.144, 1.364, 1.639, 1.716, 1.705, 1.683, 1.639, 1.595, // K - Zn (Z = 19..30)
    1.485, 1.474, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562,
    // Ga - Kr (Z = 31..36)
    1.650, 1.727, 1.760, 1.771, 1.749, 1.727, // Rb - Cd (Z = 37..48)
    1.628, 1.606, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639,
    // In - Xe (Z = 49..54)
    1.672, 1.804, 1.881, 1.892, 1.892, 1.881,
];

/// Result of evaluating the `wB97X-D` dispersion correction in atomic units.
#[derive(Debug, Clone, PartialEq)]
pub struct Wb97xdDispResult {
    pub energy_ha: f64,
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
}

/// Compute `wB97X-D` damped pairwise dispersion energy (Eh) and analytic gradient (Eh/bohr).
///
/// `atomic_numbers` and `positions_bohr` must have equal length; ghost atoms (`Z == 0`) are skipped.
pub fn compute_wb97xd_dispersion(
    atomic_numbers: &[u8],
    positions_bohr: &[[f64; 3]],
) -> Result<Wb97xdDispResult> {
    if atomic_numbers.len() != positions_bohr.len() {
        return Err(EngineError::InvalidGeometry(
            "wB97X-D dispersion requires matching atomic_numbers and positions_bohr lengths".into(),
        ));
    }
    let n = atomic_numbers.len();
    for &z in atomic_numbers {
        if z > 54 {
            return Err(EngineError::UnsupportedFeature(format!(
                "wB97X-D empirical dispersion parameters are only defined for H-Xe (Z=1..54), got Z={z}"
            )));
        }
    }

    let mut energy = 0.0_f64;
    let mut grad = vec![[0.0_f64; 3]; n];

    for i in 0..n {
        let zi = atomic_numbers[i];
        if zi == 0 {
            continue;
        }
        let c6_i = GRIMME_D2_C6_JNM6[(zi - 1) as usize] * J_NM6_MOL_TO_AU;
        let r0_i = GRIMME_D2_R0_SCALED_ANG[(zi - 1) as usize] * ANGSTROM_TO_BOHR;
        for j in (i + 1)..n {
            let zj = atomic_numbers[j];
            if zj == 0 {
                continue;
            }
            let c6_j = GRIMME_D2_C6_JNM6[(zj - 1) as usize] * J_NM6_MOL_TO_AU;
            let r0_j = GRIMME_D2_R0_SCALED_ANG[(zj - 1) as usize] * ANGSTROM_TO_BOHR;

            let dx = positions_bohr[j][0] - positions_bohr[i][0];
            let dy = positions_bohr[j][1] - positions_bohr[i][1];
            let dz = positions_bohr[j][2] - positions_bohr[i][2];
            let r2 = dx * dx + dy * dy + dz * dz;
            if r2 < 1.0e-24 {
                continue;
            }
            let r = r2.sqrt();
            let r6 = r2 * r2 * r2;
            let c6_ij = (c6_i * c6_j).sqrt();
            let rr = r0_i + r0_j;
            let x = r / rr;
            let x2 = x * x;
            let x6 = x2 * x2 * x2;
            let x12 = x6 * x6;
            // Overflow-free form of 1 / (1 + a * x^-12)
            let f = x12 / (x12 + WB97XD_A);

            let e_ij = -WB97XD_S6 * c6_ij / r6 * f;
            energy += e_ij;

            // d/dR [-s6 * C6 / R^6 * f] = s6 * 6 * C6 / R^7 * f * (2f - 1)
            let de_dr = WB97XD_S6 * 6.0 * c6_ij / (r6 * r) * f * (2.0 * f - 1.0);
            let fac = de_dr / r;
            let gx = fac * dx;
            let gy = fac * dy;
            let gz = fac * dz;
            grad[j][0] += gx;
            grad[j][1] += gy;
            grad[j][2] += gz;
            grad[i][0] -= gx;
            grad[i][1] -= gy;
            grad[i][2] -= gz;
        }
    }

    Ok(Wb97xdDispResult {
        energy_ha: energy,
        gradient_ha_per_bohr: grad,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wb97xd_dispersion_energy_and_finite_difference_gradient() {
        // Water in Bohr
        let z = [8_u8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.221_664_87],
            [0.0, 1.430_900_68, -0.886_659_49],
            [0.0, -1.430_900_68, -0.886_659_49],
        ];
        let res = compute_wb97xd_dispersion(&z, &pos).unwrap();
        assert!(res.energy_ha < 0.0 && res.energy_ha.is_finite());

        // Central finite difference check (< 1e-10 Eh/bohr)
        let h = 1.0e-5;
        let mut max_err = 0.0_f64;
        for a in 0..z.len() {
            for k in 0..3 {
                let mut pp = pos;
                let mut pm = pos;
                pp[a][k] += h;
                pm[a][k] -= h;
                let ep = compute_wb97xd_dispersion(&z, &pp).unwrap().energy_ha;
                let em = compute_wb97xd_dispersion(&z, &pm).unwrap().energy_ha;
                let fd = (ep - em) / (2.0 * h);
                max_err = max_err.max((res.gradient_ha_per_bohr[a][k] - fd).abs());
            }
        }
        assert!(
            max_err < 1.0e-10,
            "wB97X-D disp FD grad error={max_err:.3e}"
        );

        // Translational invariance: sum of gradients == 0
        for k in 0..3 {
            let s: f64 = res.gradient_ha_per_bohr.iter().map(|g| g[k]).sum();
            assert!(s.abs() < 1.0e-15);
        }

        // Ghost atoms are skipped identically
        let z_gh = [8_u8, 1, 1, 0];
        let pos_gh = [pos[0], pos[1], pos[2], [0.5, 0.5, 0.5]];
        let r_gh = compute_wb97xd_dispersion(&z_gh, &pos_gh).unwrap();
        assert!((r_gh.energy_ha - res.energy_ha).abs() < 1.0e-16);

        // Z > 54 returns UnsupportedFeature
        assert!(matches!(
            compute_wb97xd_dispersion(&[55, 1], &[[0.0; 3], [0.0, 0.0, 3.0]]),
            Err(EngineError::UnsupportedFeature(_))
        ));
    }

    #[test]
    fn wb97xd_dispersion_constants_and_conversion() {
        assert_eq!(GRIMME_D2_C6_JNM6.len(), 54);
        assert_eq!(GRIMME_D2_R0_SCALED_ANG.len(), 54);
        // Spot-check CODATA conversion vs Psi4's rounded 17.34525495 (rel diff ~1.3e-6)
        assert!((J_NM6_MOL_TO_AU - 17.345_276_977).abs() < 1.0e-6);
        assert!((GRIMME_D2_R0_SCALED_ANG[0] - 1.001).abs() < 1.0e-12); // H
        assert!((GRIMME_D2_R0_SCALED_ANG[8] - 1.287).abs() < 1.0e-12); // F
        assert!((GRIMME_D2_R0_SCALED_ANG[30] - 1.650).abs() < 1.0e-12); // Ga
        assert!((GRIMME_D2_R0_SCALED_ANG[52] - 1.892).abs() < 1.0e-12); // I
        assert!((GRIMME_D2_C6_JNM6[52] - 31.50).abs() < 1.0e-12); // I
    }
}
