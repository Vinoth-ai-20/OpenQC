//! Analytical RHF-MP2 gradient intermediates: relaxed 1PDM, energy-weighted 1PDM,
//! Z-vector CPHF response, and backtransformed non-separable 2PDM.

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::compute_eri_tensor;
use quantum_types::{EngineError, Result};
use scf_core::RhfResult;

use crate::{Mp2Result, slice_mo_block, transform_eri_two_pairs};

/// Complete AO-basis density and 2PDM intermediates needed to contract an exact
/// analytical RHF-MP2 nuclear gradient alongside `RhfResult`.
#[derive(Debug, Clone)]
pub struct Rmp2GradientTensors {
    pub mp2: Mp2Result,
    /// Total relaxed MP2 density matrix $P^{\text{HF}} + P^{(2)}_{\text{rel}}$ (row-major $n \times n$).
    pub p_total_ao: Matrix64,
    /// Total energy-weighted density matrix $W^{\text{HF}} + W^{(2)}$ (row-major $n \times n$).
    pub w_total_ao: Matrix64,
    /// Full AO-basis correlation 2PDM plus separable $P^{(2)}\cdot P^{\text{HF}}$ cross terms,
    /// indexed as `((mu * n + nu) * n + lam) * n + sig`.
    pub corr_2pdm_ao: Vec<f64>,
}

/// Compute relaxed 1PDM, energy-weighted 1PDM, CPHF Z-vector response, and AO-basis
/// non-separable 2PDM for closed-shell RHF-MP2.
pub fn compute_rmp2_gradient_tensors(
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<Rmp2GradientTensors> {
    let n = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let n_virt = n_indep.saturating_sub(n_occ);

    let p_hf = Matrix64::from_row_major(n, n, &rhf.density_matrix)?;
    let eps = &rhf.orbital_energies_ha;

    let mut w_hf = Matrix64::zeros(n, n);
    for mu in 0..n {
        for nu in 0..=mu {
            let mut acc = 0.0;
            for i in 0..n_occ {
                acc += 2.0
                    * eps[i]
                    * rhf.mo_coefficients[mu * n_indep + i]
                    * rhf.mo_coefficients[nu * n_indep + i];
            }
            w_hf.set(mu, nu, acc);
            w_hf.set(nu, mu, acc);
        }
    }

    if n_occ == 0 || n_virt == 0 {
        let mp2 = Mp2Result {
            hf_energy_ha: rhf.total_energy_ha,
            mp2_correlation_energy_ha: 0.0,
            total_energy_ha: rhf.total_energy_ha,
            same_spin_energy_ha: 0.0,
            opposite_spin_energy_ha: 0.0,
            n_occ,
            n_virt,
        };
        return Ok(Rmp2GradientTensors {
            mp2,
            p_total_ao: p_hf,
            w_total_ao: w_hf,
            corr_2pdm_ao: vec![0.0; n * n * n * n],
        });
    }

    let c_all = slice_mo_block(&rhf.mo_coefficients, n, n_indep, 0, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;
    let mo_eri = transform_eri_two_pairs(
        &ao_eri, n, &c_all, n_indep, &c_all, n_indep, &c_all, n_indep, &c_all, n_indep,
    );
    let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_indep + r) * n_indep + s
    };

    // Build MP2 amplitudes t[i,a,j,b] and spin-free tilde_t = 2 t[i,a,j,b] - t[i,b,j,a]
    let nv = n_virt;
    let mut t2 = vec![0.0; n_occ * nv * n_occ * nv];
    let mut tt2 = vec![0.0; n_occ * nv * n_occ * nv];
    let iajb_idx = |i: usize, a: usize, j: usize, b: usize| -> usize {
        ((i * nv + a) * n_occ + j) * nv + b
    };

    let mut e_os = 0.0;
    let mut e_ss = 0.0;
    for i in 0..n_occ {
        for j in 0..n_occ {
            for a in 0..nv {
                for b in 0..nv {
                    let denom = eps[i] + eps[j] - eps[n_occ + a] - eps[n_occ + b];
                    if denom.abs() < 1.0e-12 {
                        continue;
                    }
                    let g_iajb = mo_eri[idx4(i, n_occ + a, j, n_occ + b)];
                    let g_ibja = mo_eri[idx4(i, n_occ + b, j, n_occ + a)];
                    let t_ijab = g_iajb / denom;
                    let t_ijba = g_ibja / denom;
                    let tt_ijab = 2.0 * t_ijab - t_ijba;
                    t2[iajb_idx(i, a, j, b)] = t_ijab;
                    tt2[iajb_idx(i, a, j, b)] = tt_ijab;
                    e_os += g_iajb * t_ijab;
                    e_ss += g_iajb * (t_ijab - t_ijba);
                }
            }
        }
    }
    let e_corr = e_os + e_ss;
    let mp2 = Mp2Result {
        hf_energy_ha: rhf.total_energy_ha,
        mp2_correlation_energy_ha: e_corr,
        total_energy_ha: rhf.total_energy_ha + e_corr,
        same_spin_energy_ha: e_ss,
        opposite_spin_energy_ha: e_os,
        n_occ,
        n_virt,
    };

    // Unrelaxed MP2 1PDM blocks P^(2)_oo and P^(2)_vv
    let mut p2_mo = vec![0.0; n_indep * n_indep];
    for i in 0..n_occ {
        for j in 0..=i {
            let mut acc = 0.0;
            for k in 0..n_occ {
                for a in 0..nv {
                    for b in 0..nv {
                        acc -= 2.0 * t2[iajb_idx(i, a, k, b)] * tt2[iajb_idx(j, a, k, b)];
                    }
                }
            }
            p2_mo[i * n_indep + j] = acc;
            p2_mo[j * n_indep + i] = acc;
        }
    }
    for a in 0..nv {
        for b in 0..=a {
            let mut acc = 0.0;
            for i in 0..n_occ {
                for j in 0..n_occ {
                    for c in 0..nv {
                        acc += 2.0 * t2[iajb_idx(i, a, j, c)] * tt2[iajb_idx(i, b, j, c)];
                    }
                }
            }
            p2_mo[(n_occ + a) * n_indep + (n_occ + b)] = acc;
            p2_mo[(n_occ + b) * n_indep + (n_occ + a)] = acc;
        }
    }

    // MP2 Lagrangian L_{ai} for Z-vector equation
    let n_ov = n_occ * nv;
    let mut lag_vec = Matrix64::zeros(n_ov, 1);
    for a in 0..nv {
        for i in 0..n_occ {
            let mut val = 0.0;
            for j in 0..n_occ {
                for b in 0..nv {
                    for c in 0..nv {
                        val += 4.0
                            * tt2[iajb_idx(i, b, j, c)]
                            * mo_eri[idx4(n_occ + a, n_occ + b, j, n_occ + c)];
                    }
                }
            }
            for j in 0..n_occ {
                for k in 0..n_occ {
                    for c in 0..nv {
                        val -= 4.0
                            * tt2[iajb_idx(j, a, k, c)]
                            * mo_eri[idx4(j, i, k, n_occ + c)];
                    }
                }
            }
            for p in 0..n_indep {
                for q in 0..n_indep {
                    let p2pq = p2_mo[p * n_indep + q];
                    if p2pq.abs() < 1.0e-18 {
                        continue;
                    }
                    val += p2pq
                        * (4.0 * mo_eri[idx4(p, q, n_occ + a, i)]
                            - mo_eri[idx4(p, n_occ + a, q, i)]
                            - mo_eri[idx4(p, i, q, n_occ + a)]);
                }
            }
            lag_vec.set(a * n_occ + i, 0, val);
        }
    }

    // CPHF orbital Hessian A_{(ai),(bj)} Z_{(bj)} = L_{(ai)}
    let mut cphf_a = Matrix64::zeros(n_ov, n_ov);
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
                    let coul_exch = 4.0 * mo_eri[idx4(n_occ + a, i, n_occ + b, j)]
                        - mo_eri[idx4(n_occ + a, n_occ + b, i, j)]
                        - mo_eri[idx4(n_occ + a, j, i, n_occ + b)];
                    cphf_a.set(r, c, diag + coul_exch);
                }
            }
        }
    }
    let z_vec = cphf_a.solve_linear(&lag_vec).map_err(|e| {
        EngineError::LinearAlgebra(format!("MP2 CPHF Z-vector solve failed: {e}"))
    })?;
    for a in 0..nv {
        for i in 0..n_occ {
            let p_ai = -0.5 * z_vec.get(a * n_occ + i, 0);
            p2_mo[(n_occ + a) * n_indep + i] = p_ai;
            p2_mo[i * n_indep + (n_occ + a)] = p_ai;
        }
    }

    // Correlation energy-weighted density matrix W^(2)_mo
    let mut w2_mo = vec![0.0; n_indep * n_indep];

    // I_oo[k, i] = 4 sum_{j,a,b} tt_{ij}^{ab} (ka|jb)
    let mut i_oo = vec![0.0; n_occ * n_occ];
    for k in 0..n_occ {
        for i in 0..n_occ {
            let mut acc = 0.0;
            for j in 0..n_occ {
                for a in 0..nv {
                    for b in 0..nv {
                        acc += 4.0
                            * tt2[iajb_idx(i, a, j, b)]
                            * mo_eri[idx4(k, n_occ + a, j, n_occ + b)];
                    }
                }
            }
            i_oo[k * n_occ + i] = acc;
        }
    }
    for k in 0..n_occ {
        for i in 0..=k {
            let mut g_p2_ki = 0.0;
            for p in 0..n_indep {
                for q in 0..n_indep {
                    let p2pq = p2_mo[p * n_indep + q];
                    if p2pq.abs() < 1.0e-18 {
                        continue;
                    }
                    g_p2_ki +=
                        p2pq * (2.0 * mo_eri[idx4(k, i, p, q)] - mo_eri[idx4(k, p, i, q)]);
                }
            }
            let val = 0.25 * (i_oo[k * n_occ + i] + i_oo[i * n_occ + k])
                + 0.5 * p2_mo[k * n_indep + i] * (eps[k] + eps[i])
                + g_p2_ki;
            w2_mo[k * n_indep + i] = val;
            w2_mo[i * n_indep + k] = val;
        }
    }

    // I_vv[c, a] = 4 sum_{i,j,b} tt_{ij}^{ab} (ic|jb)
    let mut i_vv = vec![0.0; nv * nv];
    for c in 0..nv {
        for a in 0..nv {
            let mut acc = 0.0;
            for i in 0..n_occ {
                for j in 0..n_occ {
                    for b in 0..nv {
                        acc += 4.0
                            * tt2[iajb_idx(i, a, j, b)]
                            * mo_eri[idx4(i, n_occ + c, j, n_occ + b)];
                    }
                }
            }
            i_vv[c * nv + a] = acc;
        }
    }
    for c in 0..nv {
        for a in 0..=c {
            let val = 0.25 * (i_vv[c * nv + a] + i_vv[a * nv + c])
                + 0.5
                    * p2_mo[(n_occ + c) * n_indep + (n_occ + a)]
                    * (eps[n_occ + c] + eps[n_occ + a]);
            w2_mo[(n_occ + c) * n_indep + (n_occ + a)] = val;
            w2_mo[(n_occ + a) * n_indep + (n_occ + c)] = val;
        }
    }

    // Mixed occ-virt W^(2)_{k, a}: 0.5 I_ov[k,a] + P^(2)_{a,k} eps[k]
    for k in 0..n_occ {
        for a in 0..nv {
            let mut i_ka = 0.0;
            for i in 0..n_occ {
                for j in 0..n_occ {
                    for b in 0..nv {
                        i_ka += 4.0
                            * tt2[iajb_idx(i, a, j, b)]
                            * mo_eri[idx4(i, k, j, n_occ + b)];
                    }
                }
            }
            let val = 0.5 * i_ka + p2_mo[(n_occ + a) * n_indep + k] * eps[k];
            w2_mo[k * n_indep + (n_occ + a)] = val;
            w2_mo[(n_occ + a) * n_indep + k] = val;
        }
    }

    // Backtransform P^(2)_ao = C P2_mo C^T and W^(2)_ao = C W2_mo C^T
    let c_mat = Matrix64::from_row_major(n, n_indep, &c_all)?;
    let p2_mat = Matrix64::from_row_major(n_indep, n_indep, &p2_mo)?;
    let w2_mat = Matrix64::from_row_major(n_indep, n_indep, &w2_mo)?;
    let p2_ao = c_mat.matmul(&p2_mat)?.matmul(&c_mat.transpose())?;
    let w2_ao = c_mat.matmul(&w2_mat)?.matmul(&c_mat.transpose())?;

    let mut p_total_ao = Matrix64::zeros(n, n);
    let mut w_total_ao = Matrix64::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            p_total_ao.set(r, c, p_hf.get(r, c) + p2_ao.get(r, c));
            w_total_ao.set(r, c, w_hf.get(r, c) + w2_ao.get(r, c));
        }
    }

    // Non-separable MO 2PDM: Gamma_nonsep[i,a,j,b] = 2 * tt2[i,a,j,b] -> AO basis
    let c_occ = slice_mo_block(&rhf.mo_coefficients, n, n_indep, 0, n_occ);
    let c_virt = slice_mo_block(&rhf.mo_coefficients, n, n_indep, n_occ, n_indep);
    let mut gamma_mo_iajb = vec![0.0; tt2.len()];
    for (dst, &src) in gamma_mo_iajb.iter_mut().zip(&tt2) {
        *dst = 2.0 * src;
    }
    let mut corr_2pdm_ao = backtransform_iajb_to_ao(
        &gamma_mo_iajb,
        n,
        &c_occ,
        n_occ,
        &c_virt,
        nv,
    );

    // Add separable P^(2)_ao * P_HF cross term: P2_{mu,nu} P_HF_{lam,sig} - 0.5 P2_{mu,lam} P_HF_{nu,sig}
    for mu in 0..n {
        for nu in 0..n {
            let p2_mn = p2_ao.get(mu, nu);
            for lam in 0..n {
                let p2_ml = p2_ao.get(mu, lam);
                let pf_ml = p_hf.get(lam, 0); // unused, read inside
                let _ = pf_ml;
                for sig in 0..n {
                    let idx = ((mu * n + nu) * n + lam) * n + sig;
                    corr_2pdm_ao[idx] +=
                        p2_mn * p_hf.get(lam, sig) - 0.5 * p2_ml * p_hf.get(nu, sig);
                }
            }
        }
    }

    Ok(Rmp2GradientTensors {
        mp2,
        p_total_ao,
        w_total_ao,
        corr_2pdm_ao,
    })
}

/// 4-quarter backtransformation of `(i, a, j, b)` tensor to AO `(mu, nu, lam, sig)`.
fn backtransform_iajb_to_ao(
    g_iajb: &[f64],
    n: usize,
    c_occ: &[f64],
    n_occ: usize,
    c_virt: &[f64],
    n_virt: usize,
) -> Vec<f64> {
    // 1) b -> sig: (i, a, j, sig)
    let mut t1 = vec![0.0; n_occ * n_virt * n_occ * n];
    for iaj in 0..(n_occ * n_virt * n_occ) {
        let sb = iaj * n_virt;
        let db = iaj * n;
        for b in 0..n_virt {
            let v = g_iajb[sb + b];
            if v == 0.0 {
                continue;
            }
            for sig in 0..n {
                t1[db + sig] += v * c_virt[sig * n_virt + b];
            }
        }
    }
    // 2) j -> lam: (i, a, lam, sig)
    let mut t2 = vec![0.0; n_occ * n_virt * n * n];
    for ia in 0..(n_occ * n_virt) {
        let sb = ia * n_occ * n;
        let db = ia * n * n;
        for j in 0..n_occ {
            for lam in 0..n {
                let w = c_occ[lam * n_occ + j];
                if w == 0.0 {
                    continue;
                }
                for sig in 0..n {
                    t2[db + lam * n + sig] += w * t1[sb + j * n + sig];
                }
            }
        }
    }
    drop(t1);
    // 3) a -> nu: (i, nu, lam, sig)
    let n2 = n * n;
    let mut t3 = vec![0.0; n_occ * n * n2];
    for i in 0..n_occ {
        let sb = i * n_virt * n2;
        let db = i * n * n2;
        for a in 0..n_virt {
            for nu in 0..n {
                let w = c_virt[nu * n_virt + a];
                if w == 0.0 {
                    continue;
                }
                let src = &t2[sb + a * n2..sb + (a + 1) * n2];
                let dst = &mut t3[db + nu * n2..db + (nu + 1) * n2];
                for ls in 0..n2 {
                    dst[ls] += w * src[ls];
                }
            }
        }
    }
    drop(t2);
    // 4) i -> mu: (mu, nu, lam, sig)
    let n3 = n * n2;
    let mut ao = vec![0.0; n * n3];
    for i in 0..n_occ {
        let src = &t3[i * n3..(i + 1) * n3];
        for mu in 0..n {
            let w = c_occ[mu * n_occ + i];
            if w == 0.0 {
                continue;
            }
            let dst = &mut ao[mu * n3..(mu + 1) * n3];
            for r in 0..n3 {
                dst[r] += w * src[r];
            }
        }
    }
    ao
}
