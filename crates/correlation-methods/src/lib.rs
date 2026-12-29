//! Post-HF wavefunctions: Restricted Møller-Plesset second-order perturbation theory (`MP2`)
//! and Configuration Interaction Singles (`CIS`) singlet excited states.

pub mod casscf;
pub mod ccsd;
pub mod mp2_grad;
pub mod tddft;

use basis_sets::BasisSet;
use compute_backend::ComputeBackend;
use linear_algebra::Matrix64;
use molecular_integrals::{compute_eri_tensor, compute_one_electron_integrals};
use molecule_model::Molecule;
use quantum_types::constants::HARTREE_TO_EV;
use quantum_types::{EngineError, Result};
use rayon::prelude::*;
use scf_core::{RhfResult, UhfResult};
use serde::{Deserialize, Serialize};

pub use casscf::{CasscfResult, run_casscf};
pub use ccsd::{CcsdResult, run_rhf_ccsd, run_uhf_ccsd};
pub use mp2_grad::{Rmp2GradientTensors, compute_rmp2_gradient_tensors};
pub use tddft::{TddftMode, run_tddft};

/// Converged Restricted MP2 result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Mp2Result {
    pub hf_energy_ha: f64,
    pub mp2_correlation_energy_ha: f64,
    pub total_energy_ha: f64,
    pub same_spin_energy_ha: f64,
    pub opposite_spin_energy_ha: f64,
    pub n_occ: usize,
    pub n_virt: usize,
}

/// Single singlet CIS excited state.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CisState {
    pub state_index: usize,
    pub excitation_energy_ha: f64,
    pub excitation_energy_ev: f64,
    pub total_energy_ha: f64,
    pub oscillator_strength: f64,
    pub transition_dipole_au: [f64; 3],
    pub dominant_transitions: Vec<(usize, usize, f64)>,
}

/// Output of a Singlet CIS vertical excited-state calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CisResult {
    pub ground_state_energy_ha: f64,
    pub n_occ: usize,
    pub n_virt: usize,
    pub states: Vec<CisState>,
}

/// Perform exact $O(N^5)$ AO-to-MO 4-quarter integral transformation to evaluate Restricted MP2 energy:
/// $$E^{(2)} = \sum_{i,j < n_{\text{occ}}} \sum_{a,b \ge n_{\text{occ}}} \frac{(ia|jb)[2(ia|jb) - (ib|ja)]}{\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b}$$
pub fn run_rmp2(basis: &BasisSet, rhf: &RhfResult) -> Result<Mp2Result> {
    let n_basis = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let n_virt = n_indep.saturating_sub(n_occ);
    if n_occ == 0 || n_virt == 0 {
        return Ok(Mp2Result {
            hf_energy_ha: rhf.total_energy_ha,
            mp2_correlation_energy_ha: 0.0,
            total_energy_ha: rhf.total_energy_ha,
            same_spin_energy_ha: 0.0,
            opposite_spin_energy_ha: 0.0,
            n_occ,
            n_virt,
        });
    }

    let c_occ = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, 0, n_occ);
    let c_virt = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, n_occ, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;

    // 4-index quarter transformation -> (i, a, j, b)
    let mo_iajb = transform_eri_two_pairs(
        &ao_eri, n_basis, &c_occ, n_occ, &c_virt, n_virt, &c_occ, n_occ, &c_virt, n_virt,
    );

    let eps = &rhf.orbital_energies_ha;
    let mut e_os = 0.0;
    let mut e_ss = 0.0;

    for i in 0..n_occ {
        for j in 0..n_occ {
            for a in 0..n_virt {
                for b in 0..n_virt {
                    let denom = eps[i] + eps[j] - eps[n_occ + a] - eps[n_occ + b];
                    if denom.abs() < 1.0e-12 {
                        continue;
                    }
                    let iajb = mo_iajb[((i * n_virt + a) * n_occ + j) * n_virt + b];
                    let ibja = mo_iajb[((i * n_virt + b) * n_occ + j) * n_virt + a];
                    e_os += (iajb * iajb) / denom;
                    e_ss += (iajb * (iajb - ibja)) / denom;
                }
            }
        }
    }

    let e_corr = e_os + e_ss;
    Ok(Mp2Result {
        hf_energy_ha: rhf.total_energy_ha,
        mp2_correlation_energy_ha: e_corr,
        total_energy_ha: rhf.total_energy_ha + e_corr,
        same_spin_energy_ha: e_ss,
        opposite_spin_energy_ha: e_os,
        n_occ,
        n_virt,
    })
}

/// Perform density-fitted Restricted MP2 (`RI-MP2`) using precomputed orthogonalized three-center
/// integrals `df` ($B^P_{\mu\nu}$), avoiding any $O(N^4)$ integral tensor allocation.
pub fn run_df_rmp2(df: &molecular_integrals::DfIntegrals, rhf: &RhfResult) -> Result<Mp2Result> {
    let n_basis = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let n_virt = n_indep.saturating_sub(n_occ);
    if n_occ == 0 || n_virt == 0 {
        return Ok(Mp2Result {
            hf_energy_ha: rhf.total_energy_ha,
            mp2_correlation_energy_ha: 0.0,
            total_energy_ha: rhf.total_energy_ha,
            same_spin_energy_ha: 0.0,
            opposite_spin_energy_ha: 0.0,
            n_occ,
            n_virt,
        });
    }

    let c_occ_vec = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, 0, n_occ);
    let c_virt_vec = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, n_occ, n_indep);
    let c_occ = Matrix64::from_row_major(n_basis, n_occ, &c_occ_vec)?;
    let c_virt = Matrix64::from_row_major(n_basis, n_virt, &c_virt_vec)?;
    let b_ia = df.transform_to_ov(&c_occ, &c_virt);
    let n_aux = df.n_aux;
    let eps = &rhf.orbital_energies_ha;

    let pairs: Vec<(usize, usize)> = (0..n_occ)
        .flat_map(|i| (0..=i).map(move |j| (i, j)))
        .collect();

    let (e_os, e_ss) = pairs
        .into_par_iter()
        .map(|(i, j)| {
            let weight = if i == j { 1.0 } else { 2.0 };
            let mut os_ij = 0.0_f64;
            let mut ss_ij = 0.0_f64;
            let mut g_ab = vec![0.0_f64; n_virt * n_virt];
            let bi_off = i * n_virt * n_aux;
            let bj_off = j * n_virt * n_aux;
            // G[a, b] = sum_P B_i[a, P] * B_j[b, P]
            for a in 0..n_virt {
                let row_a = &b_ia[bi_off + a * n_aux..bi_off + (a + 1) * n_aux];
                for b in 0..n_virt {
                    let row_b = &b_ia[bj_off + b * n_aux..bj_off + (b + 1) * n_aux];
                    let mut acc = 0.0_f64;
                    for p in 0..n_aux {
                        acc += row_a[p] * row_b[p];
                    }
                    g_ab[a * n_virt + b] = acc;
                }
            }
            for a in 0..n_virt {
                for b in 0..n_virt {
                    let denom = eps[i] + eps[j] - eps[n_occ + a] - eps[n_occ + b];
                    if denom.abs() < 1.0e-12 {
                        continue;
                    }
                    let iajb = g_ab[a * n_virt + b];
                    let ibja = g_ab[b * n_virt + a];
                    os_ij += (iajb * iajb) / denom;
                    ss_ij += (iajb * (iajb - ibja)) / denom;
                }
            }
            (weight * os_ij, weight * ss_ij)
        })
        .reduce(|| (0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));

    let e_corr = e_os + e_ss;
    Ok(Mp2Result {
        hf_energy_ha: rhf.total_energy_ha,
        mp2_correlation_energy_ha: e_corr,
        total_energy_ha: rhf.total_energy_ha + e_corr,
        same_spin_energy_ha: e_ss,
        opposite_spin_energy_ha: e_os,
        n_occ,
        n_virt,
    })
}

/// Perform exact $O(N^5)$ Unrestricted MP2 (`UMP2`) evaluation on a converged UHF reference.
pub fn run_ump2(basis: &BasisSet, uhf: &UhfResult) -> Result<Mp2Result> {
    let n_basis = uhf.n_basis;
    let n_indep = uhf.n_independent;
    let na = uhf.n_alpha;
    let nb = uhf.n_beta;
    let nva = n_indep.saturating_sub(na);
    let nvb = n_indep.saturating_sub(nb);
    if (na == 0 && nb == 0) || (nva == 0 && nvb == 0) {
        return Ok(Mp2Result {
            hf_energy_ha: uhf.total_energy_ha,
            mp2_correlation_energy_ha: 0.0,
            total_energy_ha: uhf.total_energy_ha,
            same_spin_energy_ha: 0.0,
            opposite_spin_energy_ha: 0.0,
            n_occ: na,
            n_virt: nva,
        });
    }

    let ca_occ = slice_mo_block(&uhf.alpha_mo_coefficients, n_basis, n_indep, 0, na);
    let ca_virt = slice_mo_block(&uhf.alpha_mo_coefficients, n_basis, n_indep, na, n_indep);
    let cb_occ = slice_mo_block(&uhf.beta_mo_coefficients, n_basis, n_indep, 0, nb);
    let cb_virt = slice_mo_block(&uhf.beta_mo_coefficients, n_basis, n_indep, nb, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;

    let eps_a = &uhf.alpha_orbital_energies_ha;
    let eps_b = &uhf.beta_orbital_energies_ha;

    let mut e_aa = 0.0;
    if na >= 2 && nva >= 2 {
        let mo_aa = transform_eri_two_pairs(
            &ao_eri, n_basis, &ca_occ, na, &ca_virt, nva, &ca_occ, na, &ca_virt, nva,
        );
        for i in 0..na {
            for j in 0..na {
                for a in 0..nva {
                    for b in 0..nva {
                        let denom = eps_a[i] + eps_a[j] - eps_a[na + a] - eps_a[na + b];
                        if denom.abs() < 1.0e-12 {
                            continue;
                        }
                        let iajb = mo_aa[((i * nva + a) * na + j) * nva + b];
                        let ibja = mo_aa[((i * nva + b) * na + j) * nva + a];
                        let diff = iajb - ibja;
                        e_aa += 0.25 * (diff * diff) / denom;
                    }
                }
            }
        }
    }

    let mut e_bb = 0.0;
    if nb >= 2 && nvb >= 2 {
        let mo_bb = transform_eri_two_pairs(
            &ao_eri, n_basis, &cb_occ, nb, &cb_virt, nvb, &cb_occ, nb, &cb_virt, nvb,
        );
        for i in 0..nb {
            for j in 0..nb {
                for a in 0..nvb {
                    for b in 0..nvb {
                        let denom = eps_b[i] + eps_b[j] - eps_b[nb + a] - eps_b[nb + b];
                        if denom.abs() < 1.0e-12 {
                            continue;
                        }
                        let iajb = mo_bb[((i * nvb + a) * nb + j) * nvb + b];
                        let ibja = mo_bb[((i * nvb + b) * nb + j) * nvb + a];
                        let diff = iajb - ibja;
                        e_bb += 0.25 * (diff * diff) / denom;
                    }
                }
            }
        }
    }

    let mut e_ab = 0.0;
    if na > 0 && nb > 0 && nva > 0 && nvb > 0 {
        let mo_ab = transform_eri_two_pairs(
            &ao_eri, n_basis, &ca_occ, na, &ca_virt, nva, &cb_occ, nb, &cb_virt, nvb,
        );
        for i in 0..na {
            for j in 0..nb {
                for a in 0..nva {
                    for b in 0..nvb {
                        let denom = eps_a[i] + eps_b[j] - eps_a[na + a] - eps_b[nb + b];
                        if denom.abs() < 1.0e-12 {
                            continue;
                        }
                        let iajb = mo_ab[((i * nva + a) * nb + j) * nvb + b];
                        e_ab += (iajb * iajb) / denom;
                    }
                }
            }
        }
    }

    let e_ss = e_aa + e_bb;
    let e_corr = e_ss + e_ab;
    Ok(Mp2Result {
        hf_energy_ha: uhf.total_energy_ha,
        mp2_correlation_energy_ha: e_corr,
        total_energy_ha: uhf.total_energy_ha + e_corr,
        same_spin_energy_ha: e_ss,
        opposite_spin_energy_ha: e_ab,
        n_occ: na,
        n_virt: nva,
    })
}

/// Compute lowest `n_states` singlet CIS vertical excitation energies and oscillator strengths:
/// $$A_{ia, jb} = \delta_{ij}\delta_{ab}(\varepsilon_a - \varepsilon_i) + 2(ia|jb) - (ij|ab)$$
pub fn run_cis(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    rhf: &RhfResult,
    n_states: usize,
) -> Result<CisResult> {
    let n_basis = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let n_virt = n_indep.saturating_sub(n_occ);
    let n_ov = n_occ * n_virt;
    if n_ov == 0 || n_states == 0 {
        return Err(EngineError::InvalidGeometry(
            "CIS requires at least one occupied and one virtual orbital".into(),
        ));
    }

    let n_roots = n_states.min(n_ov);
    let c_occ = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, 0, n_occ);
    let c_virt = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, n_occ, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;

    // Transform both (ia|jb) Coulomb and (ij|ab) Exchange blocks
    let mo_iajb = transform_eri_two_pairs(
        &ao_eri, n_basis, &c_occ, n_occ, &c_virt, n_virt, &c_occ, n_occ, &c_virt, n_virt,
    );
    let mo_ijab = transform_eri_two_pairs(
        &ao_eri, n_basis, &c_occ, n_occ, &c_occ, n_occ, &c_virt, n_virt, &c_virt, n_virt,
    );

    let eps = &rhf.orbital_energies_ha;
    let mut a_mat = Matrix64::zeros(n_ov, n_ov);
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
                    let ijab = mo_ijab[((i * n_occ + j) * n_virt + a) * n_virt + b];
                    a_mat.set(row, col, diag + 2.0 * iajb - ijab);
                }
            }
        }
    }

    // Solve symmetric CIS eigenvalue problem (exact full diag for n_ov <= 350, Davidson above)
    let (evals, evecs) = if n_ov <= 350 {
        let eig = backend.symmetric_eigh(&a_mat)?;
        (
            eig.eigenvalues[..n_roots].to_vec(),
            (0..n_roots)
                .map(|k| {
                    (0..n_ov)
                        .map(|r| eig.eigenvectors.get(r, k))
                        .collect::<Vec<f64>>()
                })
                .collect::<Vec<_>>(),
        )
    } else {
        davidson_lowest_eigenpairs(&a_mat, n_roots, 200, 1.0e-8)?
    };

    // Electronic transition dipole MO integrals: <i | r_q | a>
    let ints_1e = compute_one_electron_integrals(molecule, basis)?;
    let dx_mo = transform_1e_ov(&ints_1e.dipole_x, &c_occ, n_basis, n_occ, &c_virt, n_virt);
    let dy_mo = transform_1e_ov(&ints_1e.dipole_y, &c_occ, n_basis, n_occ, &c_virt, n_virt);
    let dz_mo = transform_1e_ov(&ints_1e.dipole_z, &c_occ, n_basis, n_occ, &c_virt, n_virt);

    let mut states = Vec::with_capacity(n_roots);
    for (root_idx, (&d_e, vec_x)) in evals.iter().zip(evecs.iter()).enumerate() {
        let mut mu_x = 0.0;
        let mut mu_y = 0.0;
        let mut mu_z = 0.0;
        let mut transitions: Vec<(usize, usize, f64)> = Vec::new();
        for i in 0..n_occ {
            for a in 0..n_virt {
                let k = i * n_virt + a;
                let coeff = vec_x[k];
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

        // Singlet spin factor sqrt(2) on electronic transition dipole
        let s2 = std::f64::consts::SQRT_2;
        let t_dip = [-s2 * mu_x, -s2 * mu_y, -s2 * mu_z];
        let dip_sq = t_dip[0] * t_dip[0] + t_dip[1] * t_dip[1] + t_dip[2] * t_dip[2];
        let osc = (2.0 / 3.0) * d_e.max(0.0) * dip_sq;

        states.push(CisState {
            state_index: root_idx + 1,
            excitation_energy_ha: d_e,
            excitation_energy_ev: d_e * HARTREE_TO_EV,
            total_energy_ha: rhf.total_energy_ha + d_e,
            oscillator_strength: osc,
            transition_dipole_au: t_dip,
            dominant_transitions: transitions,
        });
    }

    Ok(CisResult {
        ground_state_energy_ha: rhf.total_energy_ha,
        n_occ,
        n_virt,
        states,
    })
}

fn davidson_lowest_eigenpairs(
    a_mat: &Matrix64,
    n_roots: usize,
    max_iter: usize,
    tol: f64,
) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
    let n = a_mat.nrows();
    let mut diag_idx: Vec<(usize, f64)> = (0..n).map(|i| (i, a_mat.get(i, i))).collect();
    diag_idx.sort_by(|x, y| x.1.partial_cmp(&y.1).unwrap_or(std::cmp::Ordering::Equal));

    let init_dim = (n_roots * 2).min(n);
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity((n_roots * 8).min(n));
    for &(idx, _) in diag_idx.iter().take(init_dim) {
        let mut v = vec![0.0; n];
        v[idx] = 1.0;
        basis.push(v);
    }

    let max_subspace = (n_roots * 10).min(n).max(init_dim + n_roots);

    for _iter in 0..max_iter {
        let m = basis.len();
        let mut sigma: Vec<Vec<f64>> = Vec::with_capacity(m);
        for v in &basis {
            let mut av = vec![0.0; n];
            for (r, out_r) in av.iter_mut().enumerate() {
                let mut acc = 0.0;
                for (c, &vc) in v.iter().enumerate() {
                    acc += a_mat.get(r, c) * vc;
                }
                *out_r = acc;
            }
            sigma.push(av);
        }

        let mut h_sub = Matrix64::zeros(m, m);
        for (i, bi) in basis.iter().enumerate() {
            for (j, sj) in sigma.iter().enumerate().take(i + 1) {
                let val: f64 = bi.iter().zip(sj.iter()).map(|(&a, &b)| a * b).sum();
                h_sub.set(i, j, val);
                h_sub.set(j, i, val);
            }
        }
        let eig = h_sub.symmetric_eigh()?;

        let mut ritz_vecs = Vec::with_capacity(n_roots);
        let mut residuals = Vec::with_capacity(n_roots);
        let mut max_res = 0.0_f64;

        for k in 0..n_roots {
            let lambda = eig.eigenvalues[k];
            let mut xk = vec![0.0; n];
            let mut axk = vec![0.0; n];
            for b_idx in 0..m {
                let c = eig.eigenvectors.get(b_idx, k);
                for r in 0..n {
                    xk[r] += c * basis[b_idx][r];
                    axk[r] += c * sigma[b_idx][r];
                }
            }
            let mut rk = vec![0.0; n];
            let mut r_norm_sq = 0.0;
            for r in 0..n {
                let v = axk[r] - lambda * xk[r];
                rk[r] = v;
                r_norm_sq += v * v;
            }
            max_res = max_res.max(r_norm_sq.sqrt());
            ritz_vecs.push(xk);
            residuals.push((lambda, rk, r_norm_sq.sqrt()));
        }

        if max_res < tol {
            return Ok((eig.eigenvalues[..n_roots].to_vec(), ritz_vecs));
        }

        if m + n_roots > max_subspace {
            basis = ritz_vecs;
            continue;
        }

        for (lambda, rk, r_nrm) in residuals {
            if r_nrm < tol {
                continue;
            }
            let mut t = vec![0.0; n];
            for r in 0..n {
                let denom = a_mat.get(r, r) - lambda;
                let safe_d = if denom.abs() < 1.0e-4 {
                    denom.signum() * 1.0e-4
                } else {
                    denom
                };
                t[r] = -rk[r] / safe_d;
            }
            for u in &basis {
                let dot: f64 = t.iter().zip(u.iter()).map(|(&a, &b)| a * b).sum();
                for (ti, &ui) in t.iter_mut().zip(u.iter()) {
                    *ti -= dot * ui;
                }
            }
            let tn = t.iter().map(|&x| x * x).sum::<f64>().sqrt();
            if tn > 1.0e-10 {
                for ti in &mut t {
                    *ti /= tn;
                }
                basis.push(t);
            }
        }
    }

    Err(EngineError::Numerical(
        "CIS Davidson eigensolver did not converge within max_iter".into(),
    ))
}

pub(crate) fn slice_mo_block(
    mo_row_major: &[f64],
    n_basis: usize,
    n_indep: usize,
    start_col: usize,
    end_col: usize,
) -> Vec<f64> {
    let ncols = end_col - start_col;
    let mut out = Vec::with_capacity(n_basis * ncols);
    for r in 0..n_basis {
        for c in start_col..end_col {
            out.push(mo_row_major[r * n_indep + c]);
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn transform_eri_two_pairs(
    ao: &[f64],
    n: usize,
    c1: &[f64],
    n1: usize,
    c2: &[f64],
    n2: usize,
    c3: &[f64],
    n3: usize,
    c4: &[f64],
    n4: usize,
) -> Vec<f64> {
    // 1) (p,q,r,s) -> (i1, q, r, s)
    let p_stride = n * n * n;
    let mut t1 = vec![0.0; n1 * p_stride];
    t1.par_chunks_mut(p_stride)
        .enumerate()
        .for_each(|(i1, dst)| {
            for p in 0..n {
                let w = c1[p * n1 + i1];
                if w == 0.0 {
                    continue;
                }
                let src = &ao[p * p_stride..(p + 1) * p_stride];
                for k in 0..p_stride {
                    dst[k] += w * src[k];
                }
            }
        });

    // 2) -> (i1, i2, r, s)
    let n2_rem = n * n;
    let mut t2 = vec![0.0; n1 * n2 * n2_rem];
    t2.par_chunks_mut(n2 * n2_rem)
        .enumerate()
        .for_each(|(i1, dst_i1)| {
            for q in 0..n {
                let src = &t1[(i1 * n + q) * n2_rem..(i1 * n + q + 1) * n2_rem];
                for i2 in 0..n2 {
                    let w = c2[q * n2 + i2];
                    if w == 0.0 {
                        continue;
                    }
                    let dst = &mut dst_i1[i2 * n2_rem..(i2 + 1) * n2_rem];
                    for k in 0..n2_rem {
                        dst[k] += w * src[k];
                    }
                }
            }
        });
    drop(t1);

    // 3) -> (i1, i2, i3, s)
    let mut t3 = vec![0.0; n1 * n2 * n3 * n];
    t3.par_chunks_mut(n3 * n)
        .enumerate()
        .for_each(|(i12, dst)| {
            let s_base = i12 * n * n;
            for r in 0..n {
                for i3 in 0..n3 {
                    let w = c3[r * n3 + i3];
                    if w == 0.0 {
                        continue;
                    }
                    for s in 0..n {
                        dst[i3 * n + s] += w * t2[s_base + r * n + s];
                    }
                }
            }
        });
    drop(t2);

    // 4) -> (i1, i2, i3, i4)
    let mut out = vec![0.0; n1 * n2 * n3 * n4];
    out.par_chunks_mut(n4).enumerate().for_each(|(i123, dst)| {
        let s_base = i123 * n;
        for s in 0..n {
            let sval = t3[s_base + s];
            if sval == 0.0 {
                continue;
            }
            for i4 in 0..n4 {
                dst[i4] += sval * c4[s * n4 + i4];
            }
        }
    });
    out
}

pub(crate) fn transform_1e_ov(
    mat: &Matrix64,
    c_occ: &[f64],
    n: usize,
    n_occ: usize,
    c_virt: &[f64],
    n_virt: usize,
) -> Vec<f64> {
    let mut tmp = vec![0.0; n * n_virt];
    for mu in 0..n {
        for nu in 0..n {
            let mval = mat.get(mu, nu);
            if mval == 0.0 {
                continue;
            }
            for a in 0..n_virt {
                tmp[mu * n_virt + a] += mval * c_virt[nu * n_virt + a];
            }
        }
    }
    let mut out = vec![0.0; n_occ * n_virt];
    for i in 0..n_occ {
        for mu in 0..n {
            let w = c_occ[mu * n_occ + i];
            if w == 0.0 {
                continue;
            }
            for a in 0..n_virt {
                out[i * n_virt + a] += w * tmp[mu * n_virt + a];
            }
        }
    }
    out
}
