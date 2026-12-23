//! Harmonic vibrational frequency analysis (`Freq`), semi-numerical Cartesian Hessian,
//! Eckart mass-weighted projection, IR/Raman intensities, VPT2 anharmonic shifts, and RRHO thermochemistry.

pub mod anharmonic;
pub mod raman;

use std::f64::consts::PI;

pub use anharmonic::{AnharmonicModeResult, AnharmonicResult, compute_anharmonic_vpt2};
pub use raman::{RamanModeResult, RamanResult, compute_raman_spectrum};

use gradients::NuclearGradient;
use linear_algebra::Matrix64;
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Result};
use serde::{Deserialize, Serialize};

// Exact CODATA 2018 / NIST physical constants in SI
const HARTREE_J: f64 = 4.359_744_722_207_1e-18;
const BOHR_M: f64 = 5.291_772_109_03e-11;
const AMU_KG: f64 = 1.660_539_066_60e-27;
const C_M_S: f64 = 2.997_924_58e8;
const C_CM_S: f64 = 2.997_924_58e10;
const H_J_S: f64 = 6.626_070_15e-34;
const KB_J_K: f64 = 1.380_649e-23;
const NA_MOL: f64 = 6.022_140_76e23;
const E_C: f64 = 1.602_176_634e-19;
const EPS0_SI: f64 = 8.854_187_812_8e-12;
const STD_PRESSURE_PA: f64 = 101_325.0; // 1 atm (Gaussian 16 standard)

/// Single harmonic vibrational normal mode.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VibrationalMode {
    pub mode_index: usize,
    /// Harmonic frequency in $\text{cm}^{-1}$ (negative indicates imaginary frequency).
    pub frequency_cm1: f64,
    pub reduced_mass_amu: f64,
    pub force_constant_mdyne_per_a: f64,
    pub ir_intensity_km_per_mol: f64,
    /// Normalized un-mass-weighted Cartesian displacements `[dx, dy, dz; n_atoms]`.
    pub displacement_vectors: Vec<[f64; 3]>,
}

/// Ideal-gas Rigid-Rotor Harmonic-Oscillator (RRHO) thermochemical summary.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Thermochemistry {
    pub temperature_k: f64,
    pub pressure_atm: f64,
    pub rotational_symmetry_number: usize,
    pub is_linear: bool,
    pub rotational_temperatures_k: Vec<f64>,
    pub zero_point_energy_ha: f64,
    pub thermal_correction_energy_ha: f64,
    pub thermal_correction_enthalpy_ha: f64,
    pub thermal_correction_gibbs_ha: f64,
    pub entropy_total_cal_per_mol_k: f64,
    pub electronic_energy_ha: f64,
    pub sum_electronic_and_zpe_ha: f64,
    pub sum_electronic_and_thermal_energy_ha: f64,
    pub sum_electronic_and_thermal_enthalpy_ha: f64,
    pub sum_electronic_and_thermal_gibbs_ha: f64,
}

/// Complete output of a `Freq` vibrational and thermochemical calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrequencyResult {
    pub electronic_energy_ha: f64,
    pub hessian_hartree_per_bohr2: Vec<f64>,
    pub dipole_derivatives_au: Vec<f64>,
    pub modes: Vec<VibrationalMode>,
    pub n_imaginary: usize,
    pub thermochemistry: Thermochemistry,
}

/// Configuration for harmonic frequency calculation.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct FreqConfig {
    /// Central finite-difference step in Bohr (default `0.005` $a_0$).
    pub step_bohr: f64,
    pub temperature_k: f64,
    pub pressure_atm: f64,
    pub symmetry_number: usize,
    /// Optional harmonic frequency scale factor (default `1.0`).
    #[serde(default = "default_scale_factor")]
    pub scale_factor: f64,
}

const fn default_scale_factor() -> f64 {
    1.0
}

impl Default for FreqConfig {
    fn default() -> Self {
        Self {
            step_bohr: 5.0e-3,
            temperature_k: 298.15,
            pressure_atm: 1.0,
            symmetry_number: 1,
            scale_factor: 1.0,
        }
    }
}

/// Compute semi-numerical Cartesian Hessian (from central finite differences of analytical gradients),
/// perform mass-weighted Eckart projection, and evaluate IR intensities and RRHO thermochemistry.
pub fn compute_frequencies<F>(
    molecule: &Molecule,
    electronic_energy_ha: f64,
    config: &FreqConfig,
    mut eval_grad_dipole: F,
) -> Result<FrequencyResult>
where
    F: FnMut(&Molecule) -> Result<(NuclearGradient, [f64; 3])>,
{
    molecule.validate()?;
    let n_atoms = molecule.atoms.len();
    let n_dim = 3 * n_atoms;
    let n_disp_atoms = n_atoms.saturating_sub(1);
    let n_disp_dim = 3 * n_disp_atoms;
    let h = config.step_bohr;

    let mut hess = vec![0.0; n_dim * n_dim];
    let mut dip_deriv = vec![0.0; 3 * n_dim]; // row-major (3 dipole components x n_dim coords)

    let base_coords: Vec<f64> = molecule
        .atoms
        .iter()
        .flat_map(|a| a.position_bohr.0)
        .collect();

    // Omit displacements of the last atom; recover its Hessian rows/columns and dipole
    // derivatives from the exact translational invariance sum rule.
    for col in 0..n_disp_dim {
        quantum_types::check_cancelled(None)?;
        let mp = {
            let _hd = quantum_types::stage_timers::scope(
                quantum_types::stage_timers::Stage::HessianDisplacements,
            );
            let mut cp = base_coords.clone();
            cp[col] += h;
            molecule_with_coords(molecule, &cp)?
        };
        let (gp, dp) = eval_grad_dipole(&mp)?;

        let mm = {
            let _hd = quantum_types::stage_timers::scope(
                quantum_types::stage_timers::Stage::HessianDisplacements,
            );
            let mut cm = base_coords.clone();
            cm[col] -= h;
            molecule_with_coords(molecule, &cm)?
        };
        let (gm, dm) = eval_grad_dipole(&mm)?;

        let _hd = quantum_types::stage_timers::scope(
            quantum_types::stage_timers::Stage::HessianDisplacements,
        );
        let inv_2h = 1.0 / (2.0 * h);
        for atom in 0..n_atoms {
            for q in 0..3 {
                let row = 3 * atom + q;
                hess[row * n_dim + col] =
                    (gp.gradient_ha_per_bohr[atom][q] - gm.gradient_ha_per_bohr[atom][q]) * inv_2h;
            }
        }
        for p in 0..3 {
            dip_deriv[p * n_dim + col] = (dp[p] - dm[p]) * inv_2h;
        }
    }

    let _hd = quantum_types::stage_timers::scope(
        quantum_types::stage_timers::Stage::HessianDisplacements,
    );
    if n_atoms > 0 {
        let last = n_atoms - 1;
        // Reconstruct last atom's columns from sum_b H[row, 3*b + q] = 0.
        for row in 0..n_dim {
            for q in 0..3 {
                let mut sum = 0.0;
                for b in 0..n_disp_atoms {
                    sum += hess[row * n_dim + (3 * b + q)];
                }
                hess[row * n_dim + (3 * last + q)] = -sum;
            }
        }
        // Symmetrize the displaced-atom block and mirror last-atom rows from columns.
        for i in 0..n_dim {
            for j in (i + 1)..n_dim {
                let avg = 0.5 * (hess[i * n_dim + j] + hess[j * n_dim + i]);
                hess[i * n_dim + j] = avg;
                hess[j * n_dim + i] = avg;
            }
        }
        // Re-enforce exact translational sum rule on the last atom's diagonal 3x3 block.
        for p in 0..3 {
            let row = 3 * last + p;
            for q in 0..3 {
                let mut sum = 0.0;
                for b in 0..n_disp_atoms {
                    sum += hess[row * n_dim + (3 * b + q)];
                }
                hess[row * n_dim + (3 * last + q)] = -sum;
            }
        }
        // Dipole derivative translational sum rule: sum_b d(mu_p)/dx_{3b+q} = Q_net * delta_{pq}.
        let q_net = f64::from(molecule.charge.0);
        for p in 0..3 {
            for q in 0..3 {
                let mut sum = 0.0;
                for b in 0..n_disp_atoms {
                    sum += dip_deriv[p * n_dim + (3 * b + q)];
                }
                let rhs = if p == q { q_net } else { 0.0 };
                dip_deriv[p * n_dim + (3 * last + q)] = rhs - sum;
            }
        }
    }

    analyze_hessian(molecule, electronic_energy_ha, hess, dip_deriv, config)
}

/// Perform mass-weighted Eckart projection, normal-mode diagonalization, IR intensities,
/// and RRHO thermochemistry on a Cartesian Hessian.
pub fn analyze_hessian(
    molecule: &Molecule,
    electronic_energy_ha: f64,
    hessian_hartree_per_bohr2: Vec<f64>,
    dipole_derivatives_au: Vec<f64>,
    config: &FreqConfig,
) -> Result<FrequencyResult> {
    let n_atoms = molecule.atoms.len();
    let n_dim = 3 * n_atoms;

    let masses: Vec<f64> = molecule.atoms.iter().map(|a| a.mass_amu).collect();
    let inv_sqrt_m: Vec<f64> = (0..n_dim).map(|i| 1.0 / masses[i / 3].sqrt()).collect();

    // Mass-weighted Hessian F_ij = H_ij / sqrt(m_i m_j)
    let mut f_mw = Matrix64::zeros(n_dim, n_dim);
    for i in 0..n_dim {
        for j in 0..n_dim {
            f_mw.set(
                i,
                j,
                hessian_hartree_per_bohr2[i * n_dim + j] * inv_sqrt_m[i] * inv_sqrt_m[j],
            );
        }
    }

    // Center of mass & Principal Moments of Inertia
    let total_mass_amu: f64 = masses.iter().sum();
    let mut com = [0.0; 3];
    for (i, a) in molecule.atoms.iter().enumerate() {
        for q in 0..3 {
            com[q] += masses[i] * a.position_bohr.0[q];
        }
    }
    for c in &mut com {
        *c /= total_mass_amu;
    }

    let mut inertia = Matrix64::zeros(3, 3);
    let q_rel: Vec<[f64; 3]> = molecule
        .atoms
        .iter()
        .map(|a| {
            [
                a.position_bohr.0[0] - com[0],
                a.position_bohr.0[1] - com[1],
                a.position_bohr.0[2] - com[2],
            ]
        })
        .collect();

    for (i, &m) in masses.iter().enumerate() {
        let [x, y, z] = q_rel[i];
        inertia.set(0, 0, inertia.get(0, 0) + m * (y * y + z * z));
        inertia.set(1, 1, inertia.get(1, 1) + m * (x * x + z * z));
        inertia.set(2, 2, inertia.get(2, 2) + m * (x * x + y * y));
        inertia.set(0, 1, inertia.get(0, 1) - m * x * y);
        inertia.set(1, 0, inertia.get(1, 0) - m * x * y);
        inertia.set(0, 2, inertia.get(0, 2) - m * x * z);
        inertia.set(2, 0, inertia.get(2, 0) - m * x * z);
        inertia.set(1, 2, inertia.get(1, 2) - m * y * z);
        inertia.set(2, 1, inertia.get(2, 1) - m * y * z);
    }

    let eig_i = inertia.symmetric_eigh()?;
    let rot_moments_amu_bohr2: Vec<f64> = eig_i
        .eigenvalues
        .iter()
        .copied()
        .filter(|&v| v > 1.0e-6)
        .collect();
    let is_linear = rot_moments_amu_bohr2.len() == 2 && n_atoms > 1;

    // Build orthonormal external translational & rotational basis in mass-weighted coordinates (Wilson-Decius-Cross / Ochterski)
    let mut ext_basis: Vec<Vec<f64>> = Vec::with_capacity(6);
    for axis in 0..3 {
        let mut t = vec![0.0; n_dim];
        for i in 0..n_atoms {
            t[3 * i + axis] = masses[i].sqrt();
        }
        ext_basis.push(t);
    }

    // Principal coordinates P = X^T q_rel; rotational generator D_{3+axis}: (P_b X_{alpha,c} - P_c X_{alpha,b}) * sqrt(m)
    let x_mat = &eig_i.eigenvectors;
    let p_coords: Vec<[f64; 3]> = q_rel
        .iter()
        .map(|q| {
            [
                x_mat.get(0, 0) * q[0] + x_mat.get(1, 0) * q[1] + x_mat.get(2, 0) * q[2],
                x_mat.get(0, 1) * q[0] + x_mat.get(1, 1) * q[1] + x_mat.get(2, 1) * q[2],
                x_mat.get(0, 2) * q[0] + x_mat.get(1, 2) * q[1] + x_mat.get(2, 2) * q[2],
            ]
        })
        .collect();

    for (a_idx, b_idx, c_idx) in [(1, 2, 0), (2, 0, 1), (0, 1, 2)] {
        let mut r = vec![0.0; n_dim];
        for i in 0..n_atoms {
            let sm = masses[i].sqrt();
            let pb = p_coords[i][b_idx];
            let pc = p_coords[i][c_idx];
            for alpha in 0..3 {
                r[3 * i + alpha] =
                    sm * (pb * x_mat.get(alpha, c_idx) - pc * x_mat.get(alpha, b_idx));
            }
        }
        let _ = a_idx;
        ext_basis.push(r);
    }

    let mut ortho_ext: Vec<Vec<f64>> = Vec::new();
    for mut v in ext_basis {
        for u in &ortho_ext {
            let dot: f64 = v.iter().zip(u.iter()).map(|(&a, &b)| a * b).sum();
            for (vi, &ui) in v.iter_mut().zip(u.iter()) {
                *vi -= dot * ui;
            }
        }
        let nrm = v.iter().map(|&x| x * x).sum::<f64>().sqrt();
        if nrm > 1.0e-8 {
            for vi in &mut v {
                *vi /= nrm;
            }
            ortho_ext.push(v);
        }
    }

    let mut proj = Matrix64::zeros(n_dim, n_dim);
    for i in 0..n_dim {
        proj.set(i, i, 1.0);
    }
    for u in &ortho_ext {
        for i in 0..n_dim {
            for j in 0..n_dim {
                proj.set(i, j, proj.get(i, j) - u[i] * u[j]);
            }
        }
    }

    let f_proj = proj.matmul(&f_mw)?.matmul(&proj)?;
    let eig_f = f_proj.symmetric_eigh()?;

    // Select internal vibrational eigenvectors (||P u_k|| > 0.5)
    let au_to_cm1 = (HARTREE_J / (BOHR_M * BOHR_M * AMU_KG)).sqrt() / (2.0 * PI * C_CM_S);
    let au_to_mdyne_a = HARTREE_J / (BOHR_M * BOHR_M) * 1.0e-2;
    // IR intensity: A_k = (N_A * pi) / (3 * c^2 * 4*pi*eps0 * 1000) * (e^2 / amu) [km/mol]
    let ir_au_to_km_mol =
        (NA_MOL * PI * E_C * E_C) / (3.0 * C_M_S * C_M_S * 4.0 * PI * EPS0_SI * AMU_KG * 1000.0);

    let mut vib_indices = Vec::new();
    for k in 0..n_dim {
        let mut norm_proj_sq = 0.0;
        for i in 0..n_dim {
            let mut pu_i = 0.0;
            for j in 0..n_dim {
                pu_i += proj.get(i, j) * eig_f.eigenvectors.get(j, k);
            }
            norm_proj_sq += eig_f.eigenvectors.get(i, k) * pu_i;
        }
        if norm_proj_sq > 0.5 {
            vib_indices.push((k, eig_f.eigenvalues[k]));
        }
    }
    vib_indices.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut modes = Vec::with_capacity(vib_indices.len());
    let mut n_imaginary = 0usize;

    for (idx, &(k, eval)) in vib_indices.iter().enumerate() {
        let raw_freq = if eval >= 0.0 {
            au_to_cm1 * eval.sqrt()
        } else {
            n_imaginary += 1;
            -au_to_cm1 * (-eval).sqrt()
        };
        let scale = if config.scale_factor > 0.0 {
            config.scale_factor
        } else {
            1.0
        };
        let freq_cm1 = if raw_freq >= 0.0 {
            raw_freq * scale
        } else {
            raw_freq
        };

        // Un-mass-weight eigenvector l_i = u_i / sqrt(m_i)
        let mut l_vec = vec![0.0; n_dim];
        let mut l_norm_sq = 0.0;
        for i in 0..n_dim {
            let l_i = eig_f.eigenvectors.get(i, k) * inv_sqrt_m[i];
            l_vec[i] = l_i;
            l_norm_sq += l_i * l_i;
        }
        let red_mass = if l_norm_sq > 0.0 {
            1.0 / l_norm_sq
        } else {
            1.0
        };
        let force_const = eval * red_mass * au_to_mdyne_a;

        let scale_disp = red_mass.sqrt();
        let mut disp = Vec::with_capacity(n_atoms);
        for a in 0..n_atoms {
            disp.push([
                l_vec[3 * a] * scale_disp,
                l_vec[3 * a + 1] * scale_disp,
                l_vec[3 * a + 2] * scale_disp,
            ]);
        }

        // IR Intensity from sum_{p in x,y,z} (sum_i (d mu_p / d R_i) * l_i)^2
        let mut dmu_dq_sq = 0.0;
        for p in 0..3 {
            let mut dmu_p = 0.0;
            for i in 0..n_dim {
                dmu_p += dipole_derivatives_au[p * n_dim + i] * l_vec[i];
            }
            dmu_dq_sq += dmu_p * dmu_p;
        }
        let ir_km_mol = dmu_dq_sq * ir_au_to_km_mol;

        modes.push(VibrationalMode {
            mode_index: idx + 1,
            frequency_cm1: freq_cm1,
            reduced_mass_amu: red_mass,
            force_constant_mdyne_per_a: force_const,
            ir_intensity_km_per_mol: ir_km_mol,
            displacement_vectors: disp,
        });
    }

    let thermochemistry = compute_rrho_thermochemistry(
        molecule,
        electronic_energy_ha,
        &modes,
        &rot_moments_amu_bohr2,
        is_linear,
        config,
    );

    Ok(FrequencyResult {
        electronic_energy_ha,
        hessian_hartree_per_bohr2,
        dipole_derivatives_au,
        modes,
        n_imaginary,
        thermochemistry,
    })
}

fn compute_rrho_thermochemistry(
    molecule: &Molecule,
    electronic_energy_ha: f64,
    modes: &[VibrationalMode],
    rot_moments_amu_bohr2: &[f64],
    is_linear: bool,
    config: &FreqConfig,
) -> Thermochemistry {
    let temp = config.temperature_k;
    let press_pa = config.pressure_atm * STD_PRESSURE_PA;
    let j_to_ha = 1.0 / HARTREE_J;
    let kb_ha_k = KB_J_K * j_to_ha;
    let r_cal_mol_k = (KB_J_K * NA_MOL) / 4.184;

    // 1) Translational (3D ideal gas)
    let total_mass_kg: f64 = molecule.atoms.iter().map(|a| a.mass_amu * AMU_KG).sum();
    let q_trans = ((2.0 * PI * total_mass_kg * KB_J_K * temp) / (H_J_S * H_J_S)).powf(1.5)
        * (KB_J_K * temp / press_pa);
    let e_trans_ha = 1.5 * kb_ha_k * temp;
    let s_trans_cal = r_cal_mol_k * (q_trans.ln() + 2.5);

    // 2) Rotational
    let rot_temps: Vec<f64> = rot_moments_amu_bohr2
        .iter()
        .map(|&i_amu_b2| {
            let i_si = i_amu_b2 * AMU_KG * BOHR_M * BOHR_M;
            (H_J_S * H_J_S) / (8.0 * PI * PI * i_si * KB_J_K)
        })
        .collect();
    let sigma = config.symmetry_number.max(1) as f64;
    let (e_rot_ha, s_rot_cal) = if rot_temps.is_empty() {
        (0.0, 0.0)
    } else if is_linear {
        let theta_r = rot_temps[0];
        let q_rot = temp / (sigma * theta_r);
        (kb_ha_k * temp, r_cal_mol_k * (q_rot.ln() + 1.0))
    } else {
        let prod_theta: f64 = rot_temps.iter().product();
        let q_rot = (PI.sqrt() / sigma) * (temp.powi(3) / prod_theta).sqrt();
        (1.5 * kb_ha_k * temp, r_cal_mol_k * (q_rot.ln() + 1.5))
    };

    // 3) Vibrational (real positive modes only)
    let mut zpe_ha = 0.0;
    let mut e_vib_ha = 0.0;
    let mut s_vib_cal = 0.0;
    for m in modes {
        if m.frequency_cm1 <= 0.0 {
            continue;
        }
        let theta_v = (H_J_S * C_CM_S * m.frequency_cm1) / KB_J_K;
        let x = theta_v / temp;
        zpe_ha += 0.5 * kb_ha_k * theta_v;
        let ex_m1 = if x > 500.0 {
            f64::INFINITY
        } else {
            x.exp() - 1.0
        };
        let e_therm_mode = if x > 500.0 {
            0.0
        } else {
            kb_ha_k * theta_v / ex_m1
        };
        e_vib_ha += 0.5 * kb_ha_k * theta_v + e_therm_mode;

        let t1 = if x > 500.0 { 0.0 } else { x / ex_m1 };
        let t2 = if x > 500.0 {
            0.0
        } else {
            (1.0 - (-x).exp()).ln()
        };
        s_vib_cal += r_cal_mol_k * (t1 - t2);
    }

    // 4) Electronic spin degeneracy entropy
    let s_elec_cal = r_cal_mol_k * f64::from(molecule.multiplicity.0).ln();

    let s_tot_cal = s_trans_cal + s_rot_cal + s_vib_cal + s_elec_cal;
    let s_tot_ha_k = (s_tot_cal * 4.184 / NA_MOL) * j_to_ha;

    let thermal_u = e_trans_ha + e_rot_ha + e_vib_ha;
    let thermal_h = thermal_u + kb_ha_k * temp;
    let thermal_g = thermal_h - temp * s_tot_ha_k;

    Thermochemistry {
        temperature_k: temp,
        pressure_atm: config.pressure_atm,
        rotational_symmetry_number: config.symmetry_number,
        is_linear,
        rotational_temperatures_k: rot_temps,
        zero_point_energy_ha: zpe_ha,
        thermal_correction_energy_ha: thermal_u,
        thermal_correction_enthalpy_ha: thermal_h,
        thermal_correction_gibbs_ha: thermal_g,
        entropy_total_cal_per_mol_k: s_tot_cal,
        electronic_energy_ha,
        sum_electronic_and_zpe_ha: electronic_energy_ha + zpe_ha,
        sum_electronic_and_thermal_energy_ha: electronic_energy_ha + thermal_u,
        sum_electronic_and_thermal_enthalpy_ha: electronic_energy_ha + thermal_h,
        sum_electronic_and_thermal_gibbs_ha: electronic_energy_ha + thermal_g,
    }
}

fn molecule_with_coords(template: &Molecule, x: &[f64]) -> Result<Molecule> {
    let atoms: Vec<Atom> = template
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| Atom {
            element: a.element,
            nuclear_charge: a.nuclear_charge,
            position_bohr: Bohr3([x[3 * i], x[3 * i + 1], x[3 * i + 2]]),
            mass_amu: a.mass_amu,
            frozen: a.frozen,
        })
        .collect();
    Molecule::new(
        template.name.clone(),
        atoms,
        template.charge,
        template.multiplicity,
    )
}
