//! Analytical Coupled-Perturbed Hartree-Fock (`CPHF`) magnetic NMR shielding tensors
//! (Ramsey diamagnetic + paramagnetic terms) and static electric-dipole polarizability tensors.

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::{compute_eri_tensor, compute_nmr_integrals, compute_one_electron_integrals};
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

use crate::RhfResult;

/// Fine-structure constant alpha (CODATA 2018): `alpha^2 * 1e6` ppm conversion factor.
const FINE_STRUCTURE_ALPHA: f64 = 7.297_352_569_3e-3;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomShieldingTensor {
    pub atom_index: usize,
    pub symbol: String,
    pub isotropic_ppm: f64,
    pub anisotropy_ppm: f64,
    pub diamagnetic_iso_ppm: f64,
    pub paramagnetic_iso_ppm: f64,
    pub eigenvalues_ppm: [f64; 3],
    /// Row-major `3x3` shielding tensor $\sigma_{\alpha\beta}$ in ppm.
    pub tensor_ppm: [f64; 9],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NmrResult {
    pub gauge_origin_bohr: [f64; 3],
    pub atom_shieldings: Vec<AtomShieldingTensor>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolarizabilityResult {
    /// Static electric dipole polarizability tensor $\alpha_{ij}$ in $a_0^3$ (row-major `3x3`).
    pub tensor_au: [f64; 9],
    pub isotropic_au: f64,
    pub anisotropy_au: f64,
}

/// Evaluate center-of-nuclear-charge molecular gauge origin in Bohr.
fn center_of_nuclear_charge(molecule: &Molecule) -> [f64; 3] {
    let mut sum_z = 0.0;
    let mut c = [0.0; 3];
    for a in &molecule.atoms {
        let z = a.nuclear_charge.abs().max(1.0e-3);
        sum_z += z;
        for q in 0..3 {
            c[q] += z * a.position_bohr.0[q];
        }
    }
    if sum_z > 0.0 {
        for v in &mut c {
            *v /= sum_z;
        }
    }
    c
}

fn transform_ao_eri_all_mo(
    ao_eri: &[f64],
    n: usize,
    c: &[f64],
    m: usize,
) -> Vec<f64> {
    // O(N^5) 4-quarter MO transformation (c is row-major n x m)
    let mut t1 = vec![0.0; n * n * n * m];
    for pqr in 0..(n * n * n) {
        let sb = pqr * n;
        let db = pqr * m;
        for s in 0..n {
            let v = ao_eri[sb + s];
            if v == 0.0 {
                continue;
            }
            for i4 in 0..m {
                t1[db + i4] += v * c[s * m + i4];
            }
        }
    }
    let mut t2 = vec![0.0; n * n * m * m];
    for pq in 0..(n * n) {
        let sb = pq * n * m;
        let db = pq * m * m;
        for r in 0..n {
            for i3 in 0..m {
                let w = c[r * m + i3];
                if w == 0.0 {
                    continue;
                }
                for i4 in 0..m {
                    t2[db + i3 * m + i4] += w * t1[sb + r * m + i4];
                }
            }
        }
    }
    drop(t1);
    let m2 = m * m;
    let mut t3 = vec![0.0; n * m * m2];
    for p in 0..n {
        let sb = p * n * m2;
        let db = p * m * m2;
        for q in 0..n {
            for i2 in 0..m {
                let w = c[q * m + i2];
                if w == 0.0 {
                    continue;
                }
                let src = &t2[sb + q * m2..sb + (q + 1) * m2];
                let dst = &mut t3[db + i2 * m2..db + (i2 + 1) * m2];
                for rs in 0..m2 {
                    dst[rs] += w * src[rs];
                }
            }
        }
    }
    drop(t2);
    let m3 = m * m2;
    let mut out = vec![0.0; m * m3];
    for p in 0..n {
        let src = &t3[p * m3..(p + 1) * m3];
        for i1 in 0..m {
            let w = c[p * m + i1];
            if w == 0.0 {
                continue;
            }
            let dst = &mut out[i1 * m3..(i1 + 1) * m3];
            for k in 0..m3 {
                dst[k] += w * src[k];
            }
        }
    }
    out
}

/// Transform AO matrix `mat` (`n x n`) into `(virt x occ)` MO block (`nv x n_occ`, row-major).
fn transform_vo_block(
    mat: &Matrix64,
    mo: &[f64],
    n: usize,
    n_indep: usize,
    n_occ: usize,
) -> Vec<f64> {
    let nv = n_indep.saturating_sub(n_occ);
    let mut tmp = vec![0.0; n * n_occ];
    for mu in 0..n {
        for nu in 0..n {
            let mval = mat.get(mu, nu);
            if mval == 0.0 {
                continue;
            }
            for i in 0..n_occ {
                tmp[mu * n_occ + i] += mval * mo[nu * n_indep + i];
            }
        }
    }
    let mut out = vec![0.0; nv * n_occ];
    for a in 0..nv {
        for mu in 0..n {
            let w = mo[mu * n_indep + (n_occ + a)];
            if w == 0.0 {
                continue;
            }
            for i in 0..n_occ {
                out[a * n_occ + i] += w * tmp[mu * n_occ + i];
            }
        }
    }
    out
}

/// Compute analytical CPHF NMR chemical shielding tensors (ppm) for closed-shell RHF/RKS orbitals
/// in the translation/rotation-invariant molecular center-of-nuclear-charge gauge.
pub fn compute_nmr_shielding(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<NmrResult> {
    let n = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let nv = n_indep.saturating_sub(n_occ);
    let n_atoms = molecule.atoms.len();
    let gauge_origin = center_of_nuclear_charge(molecule);
    let positions: Vec<[f64; 3]> = molecule.atoms.iter().map(|a| a.position_bohr.0).collect();

    let nmr_ints = compute_nmr_integrals(basis, &positions, gauge_origin)?;
    let p_hf = Matrix64::from_row_major(n, n, &rhf.density_matrix)?;
    let ppm_scale = FINE_STRUCTURE_ALPHA * FINE_STRUCTURE_ALPHA * 1.0e6;

    // Solve imaginary magnetic CPHF response: A_mag Y^B = 0.5 * L_{ai}
    let n_ov = n_occ * nv;
    let mut y_mag = [vec![0.0; n_ov], vec![0.0; n_ov], vec![0.0; n_ov]];

    if n_ov > 0 {
        let ao_eri = compute_eri_tensor(basis)?;
        let mo_eri = transform_ao_eri_all_mo(&ao_eri, n, &rhf.mo_coefficients, n_indep);
        let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
            ((p * n_indep + q) * n_indep + r) * n_indep + s
        };
        let eps = &rhf.orbital_energies_ha;

        let mut a_mag = Matrix64::zeros(n_ov, n_ov);
        for a in 0..nv {
            for i in 0..n_occ {
                let r = a * n_occ + i;
                for b in 0..nv {
                    for j in 0..n_occ {
                        let c = b * n_occ + j;
                        let diag = if a == b && i == j {
                            eps[n_occ + a] - eps[i]
                        } else {
                            0.0
                        };
                        let exch = mo_eri[idx4(n_occ + a, n_occ + b, i, j)]
                            - mo_eri[idx4(n_occ + a, j, i, n_occ + b)];
                        a_mag.set(r, c, diag - exch);
                    }
                }
            }
        }

        let mut rhs = Matrix64::zeros(n_ov, 3);
        for (beta, ang_mat) in nmr_ints.angular_momentum.iter().enumerate() {
            let l_vo = transform_vo_block(
                ang_mat,
                &rhf.mo_coefficients,
                n,
                n_indep,
                n_occ,
            );
            for (k, &lv) in l_vo.iter().enumerate().take(n_ov) {
                rhs.set(k, beta, 0.5 * lv);
            }
        }
        let y_sol = a_mag.solve_linear(&rhs).map_err(|e| {
            EngineError::LinearAlgebra(format!("NMR magnetic CPHF solve failed: {e}"))
        })?;
        for (beta, y_col) in y_mag.iter_mut().enumerate() {
            for (k, slot) in y_col.iter_mut().enumerate().take(n_ov) {
                *slot = y_sol.get(k, beta);
            }
        }
    }

    let mut atom_shieldings = Vec::with_capacity(n_atoms);
    for a_idx in 0..n_atoms {
        let mut s_dia = [0.0_f64; 9];
        for comp in 0..9 {
            let tr = p_hf.frobenius_dot(&nmr_ints.dia_per_atom[a_idx][comp])?;
            s_dia[comp] = 0.5 * ppm_scale * tr;
        }
        let dia_iso = (s_dia[0] + s_dia[4] + s_dia[8]) / 3.0;

        let pso_vo: [Vec<f64>; 3] = std::array::from_fn(|alpha| {
            transform_vo_block(
                &nmr_ints.pso_per_atom[a_idx][alpha],
                &rhf.mo_coefficients,
                n,
                n_indep,
                n_occ,
            )
        });

        let mut s_para = [0.0_f64; 9];
        for alpha in 0..3 {
            for beta in 0..3 {
                let mut acc = 0.0;
                for k in 0..n_ov {
                    acc += y_mag[beta][k] * pso_vo[alpha][k];
                }
                s_para[alpha * 3 + beta] = -2.0 * ppm_scale * acc;
            }
        }
        let para_iso = (s_para[0] + s_para[4] + s_para[8]) / 3.0;

        let mut tensor = [0.0_f64; 9];
        for k in 0..9 {
            tensor[k] = s_dia[k] + s_para[k];
        }
        // Symmetrize for principal components
        let mut sym = Matrix64::zeros(3, 3);
        for r in 0..3 {
            for c in 0..3 {
                sym.set(r, c, 0.5 * (tensor[r * 3 + c] + tensor[c * 3 + r]));
            }
        }
        let eig = sym.symmetric_eigh()?;
        let ev = [eig.eigenvalues[0], eig.eigenvalues[1], eig.eigenvalues[2]];
        let iso = (ev[0] + ev[1] + ev[2]) / 3.0;
        let aniso = ev[2] - 0.5 * (ev[0] + ev[1]);

        atom_shieldings.push(AtomShieldingTensor {
            atom_index: a_idx,
            symbol: molecule.atoms[a_idx].element.symbol.to_string(),
            isotropic_ppm: iso,
            anisotropy_ppm: aniso,
            diamagnetic_iso_ppm: dia_iso,
            paramagnetic_iso_ppm: para_iso,
            eigenvalues_ppm: ev,
            tensor_ppm: tensor,
        });
    }

    Ok(NmrResult {
        gauge_origin_bohr: gauge_origin,
        atom_shieldings,
    })
}

/// Compute analytical CPHF static electric dipole polarizability tensor $\alpha_{ij}$ in $a_0^3$.
pub fn compute_static_polarizability(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<PolarizabilityResult> {
    let n = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let nv = n_indep.saturating_sub(n_occ);
    let n_ov = n_occ * nv;

    if n_ov == 0 {
        return Ok(PolarizabilityResult {
            tensor_au: [0.0; 9],
            isotropic_au: 0.0,
            anisotropy_au: 0.0,
        });
    }

    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ao_eri = compute_eri_tensor(basis)?;
    let mo_eri = transform_ao_eri_all_mo(&ao_eri, n, &rhf.mo_coefficients, n_indep);
    let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_indep + r) * n_indep + s
    };
    let eps = &rhf.orbital_energies_ha;

    let mut a_elec = Matrix64::zeros(n_ov, n_ov);
    for a in 0..nv {
        for i in 0..n_occ {
            let r = a * n_occ + i;
            for b in 0..nv {
                for j in 0..n_occ {
                    let c = b * n_occ + j;
                    let diag = if a == b && i == j {
                        eps[n_occ + a] - eps[i]
                    } else {
                        0.0
                    };
                    let val = 4.0 * mo_eri[idx4(n_occ + a, i, n_occ + b, j)]
                        - mo_eri[idx4(n_occ + a, n_occ + b, i, j)]
                        - mo_eri[idx4(n_occ + a, j, i, n_occ + b)];
                    a_elec.set(r, c, diag + val);
                }
            }
        }
    }

    let d_mats = [&one_e.dipole_x, &one_e.dipole_y, &one_e.dipole_z];
    let d_vo: [Vec<f64>; 3] = std::array::from_fn(|axis| {
        transform_vo_block(d_mats[axis], &rhf.mo_coefficients, n, n_indep, n_occ)
    });

    let mut rhs = Matrix64::zeros(n_ov, 3);
    for (axis, d_col) in d_vo.iter().enumerate() {
        for (k, &dv) in d_col.iter().enumerate().take(n_ov) {
            rhs.set(k, axis, dv);
        }
    }
    let u_sol = a_elec.solve_linear(&rhs).map_err(|e| {
        EngineError::LinearAlgebra(format!("Electric CPHF polarizability solve failed: {e}"))
    })?;

    let mut tensor = [0.0_f64; 9];
    for (i, d_row) in d_vo.iter().enumerate() {
        for j in 0..3 {
            let mut acc = 0.0;
            for (k, &dv) in d_row.iter().enumerate().take(n_ov) {
                acc += dv * u_sol.get(k, j);
            }
            tensor[i * 3 + j] = 4.0 * acc;
        }
    }

    let iso = (tensor[0] + tensor[4] + tensor[8]) / 3.0;
    let d_xx_yy = tensor[0] - tensor[4];
    let d_yy_zz = tensor[4] - tensor[8];
    let d_zz_xx = tensor[8] - tensor[0];
    let a_xy = 0.5 * (tensor[1] + tensor[3]);
    let a_xz = 0.5 * (tensor[2] + tensor[6]);
    let a_yz = 0.5 * (tensor[5] + tensor[7]);
    let aniso = (0.5
        * (d_xx_yy * d_xx_yy
            + d_yy_zz * d_yy_zz
            + d_zz_xx * d_zz_xx
            + 6.0 * (a_xy * a_xy + a_xz * a_xz + a_yz * a_yz)))
    .sqrt();

    Ok(PolarizabilityResult {
        tensor_au: tensor,
        isotropic_au: iso,
        anisotropy_au: aniso,
    })
}
