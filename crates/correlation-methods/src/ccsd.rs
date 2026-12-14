//! Spin-orbital Coupled Cluster Singles and Doubles (`CCSD`) and perturbative
//! triples `CCSD(T)` with DIIS acceleration for RHF and UHF references.

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::compute_eri_tensor;
use quantum_types::{EngineError, Result};
use scf_core::{RhfResult, UhfResult};
use serde::{Deserialize, Serialize};

use crate::{slice_mo_block, transform_eri_two_pairs};

/// Output of a `CCSD` or `CCSD(T)` calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CcsdResult {
    pub reference_energy_ha: f64,
    pub mp2_correlation_energy_ha: f64,
    pub ccsd_correlation_energy_ha: f64,
    pub triples_correction_ha: Option<f64>,
    pub total_energy_ha: f64,
    pub t1_diagnostic: f64,
    pub max_t1_norm: f64,
    pub max_t2_norm: f64,
    pub converged: bool,
    pub iterations: usize,
    pub n_occ_spin: usize,
    pub n_virt_spin: usize,
}

/// Antisymmetrized physicist spin-orbital ERI storage partitioned by hole/particle blocks.
struct SpinEris {
    no: usize,
    nv: usize,
    /// `<ij||kl>` stored as `[((i * no + j) * no + k) * no + l]`
    oooo: Vec<f64>,
    /// `<ij||ka>` stored as `[((i * no + j) * no + k) * nv + a]`
    ooov: Vec<f64>,
    /// `<ij||ab>` stored as `[((i * no + j) * nv + a) * nv + b]`
    oovv: Vec<f64>,
    /// `<ia||jb>` stored as `[((i * nv + a) * no + j) * nv + b]`
    ovov: Vec<f64>,
    /// `<ia||bc>` stored as `[((i * nv + a) * nv + b) * nv + c]`
    ovvv: Vec<f64>,
    /// `<ab||cd>` stored as `[((a * nv + b) * nv + c) * nv + d]`
    vvvv: Vec<f64>,
}

impl SpinEris {
    #[inline]
    fn oooo(&self, i: usize, j: usize, k: usize, l: usize) -> f64 {
        self.oooo[((i * self.no + j) * self.no + k) * self.no + l]
    }
    #[inline]
    fn ooov(&self, i: usize, j: usize, k: usize, a: usize) -> f64 {
        self.ooov[((i * self.no + j) * self.no + k) * self.nv + a]
    }
    #[inline]
    fn oovv(&self, i: usize, j: usize, a: usize, b: usize) -> f64 {
        self.oovv[((i * self.no + j) * self.nv + a) * self.nv + b]
    }
    #[inline]
    fn ovov(&self, i: usize, a: usize, j: usize, b: usize) -> f64 {
        self.ovov[((i * self.nv + a) * self.no + j) * self.nv + b]
    }
    #[inline]
    fn ovvv(&self, i: usize, a: usize, b: usize, c: usize) -> f64 {
        self.ovvv[((i * self.nv + a) * self.nv + b) * self.nv + c]
    }
    #[inline]
    fn vvvv(&self, a: usize, b: usize, c: usize, d: usize) -> f64 {
        self.vvvv[((a * self.nv + b) * self.nv + c) * self.nv + d]
    }
}

/// Run canonical spin-orbital `CCSD` or `CCSD(T)` from a converged closed-shell RHF state.
pub fn run_rhf_ccsd(
    basis: &BasisSet,
    rhf: &RhfResult,
    include_triples: bool,
    max_iter: usize,
    tol: f64,
) -> Result<CcsdResult> {
    let n_basis = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let na = rhf.n_electrons / 2;
    let nb = rhf.n_electrons - na;
    let c_all = slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, 0, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;
    let mo_eri = transform_eri_two_pairs(
        &ao_eri, n_basis, &c_all, n_indep, &c_all, n_indep, &c_all, n_indep, &c_all, n_indep,
    );

    let eris = build_spin_eris_from_spatial(n_indep, na, nb, &mo_eri, &mo_eri, &mo_eri);
    let mut eps_occ = Vec::with_capacity(na + nb);
    eps_occ.extend_from_slice(&rhf.orbital_energies_ha[..na]);
    eps_occ.extend_from_slice(&rhf.orbital_energies_ha[..nb]);
    let mut eps_virt = Vec::with_capacity((n_indep - na) + (n_indep - nb));
    eps_virt.extend_from_slice(&rhf.orbital_energies_ha[na..n_indep]);
    eps_virt.extend_from_slice(&rhf.orbital_energies_ha[nb..n_indep]);

    solve_spin_ccsd(
        rhf.total_energy_ha,
        rhf.n_electrons,
        &eps_occ,
        &eps_virt,
        &eris,
        include_triples,
        max_iter,
        tol,
    )
}

/// Run canonical spin-orbital `UCCSD` or `UCCSD(T)` from a converged UHF state.
pub fn run_uhf_ccsd(
    basis: &BasisSet,
    uhf: &UhfResult,
    include_triples: bool,
    max_iter: usize,
    tol: f64,
) -> Result<CcsdResult> {
    let n_basis = uhf.n_basis;
    let n_indep = uhf.n_independent;
    let na = uhf.n_alpha;
    let nb = uhf.n_beta;
    let ca = slice_mo_block(&uhf.alpha_mo_coefficients, n_basis, n_indep, 0, n_indep);
    let cb = slice_mo_block(&uhf.beta_mo_coefficients, n_basis, n_indep, 0, n_indep);
    let ao_eri = compute_eri_tensor(basis)?;
    let eri_aa = transform_eri_two_pairs(
        &ao_eri, n_basis, &ca, n_indep, &ca, n_indep, &ca, n_indep, &ca, n_indep,
    );
    let eri_bb = transform_eri_two_pairs(
        &ao_eri, n_basis, &cb, n_indep, &cb, n_indep, &cb, n_indep, &cb, n_indep,
    );
    let eri_ab = transform_eri_two_pairs(
        &ao_eri, n_basis, &ca, n_indep, &ca, n_indep, &cb, n_indep, &cb, n_indep,
    );

    let eris = build_spin_eris_from_spatial(n_indep, na, nb, &eri_aa, &eri_bb, &eri_ab);
    let mut eps_occ = Vec::with_capacity(na + nb);
    eps_occ.extend_from_slice(&uhf.alpha_orbital_energies_ha[..na]);
    eps_occ.extend_from_slice(&uhf.beta_orbital_energies_ha[..nb]);
    let mut eps_virt = Vec::with_capacity((n_indep - na) + (n_indep - nb));
    eps_virt.extend_from_slice(&uhf.alpha_orbital_energies_ha[na..n_indep]);
    eps_virt.extend_from_slice(&uhf.beta_orbital_energies_ha[nb..n_indep]);

    solve_spin_ccsd(
        uhf.total_energy_ha,
        na + nb,
        &eps_occ,
        &eps_virt,
        &eris,
        include_triples,
        max_iter,
        tol,
    )
}

/// Map spin-orbital indices (`0..no` = alpha occ then beta occ; `0..nv` = alpha virt then beta virt)
/// and evaluate antisymmetrized physicist integral `<pq||rs> = <pq|rs> - <pq|sr>`.
fn build_spin_eris_from_spatial(
    n_indep: usize,
    na: usize,
    nb: usize,
    eri_aa: &[f64],
    eri_bb: &[f64],
    eri_ab: &[f64],
) -> SpinEris {
    let no = na + nb;
    let nva = n_indep.saturating_sub(na);
    let nvb = n_indep.saturating_sub(nb);
    let nv = nva + nvb;

    // Spin map: (spatial_mo_idx, is_beta)
    let occ_map = |idx: usize| -> (usize, bool) {
        if idx < na {
            (idx, false)
        } else {
            (idx - na, true)
        }
    };
    let virt_map = |idx: usize| -> (usize, bool) {
        if idx < nva {
            (na + idx, false)
        } else {
            (nb + (idx - nva), true)
        }
    };

    let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_indep + r) * n_indep + s
    };

    let phys_coul =
        |p: (usize, bool), q: (usize, bool), r: (usize, bool), s: (usize, bool)| -> f64 {
            if p.1 != r.1 || q.1 != s.1 {
                return 0.0;
            }
            match (p.1, q.1) {
                (false, false) => eri_aa[idx4(p.0, r.0, q.0, s.0)],
                (true, true) => eri_bb[idx4(p.0, r.0, q.0, s.0)],
                (false, true) => eri_ab[idx4(p.0, r.0, q.0, s.0)],
                (true, false) => eri_ab[idx4(q.0, s.0, p.0, r.0)],
            }
        };
    let antisym = |p: (usize, bool), q: (usize, bool), r: (usize, bool), s: (usize, bool)| -> f64 {
        phys_coul(p, q, r, s) - phys_coul(p, q, s, r)
    };

    let mut oooo = vec![0.0; no * no * no * no];
    for i in 0..no {
        for j in 0..no {
            for k in 0..no {
                for l in 0..no {
                    oooo[((i * no + j) * no + k) * no + l] =
                        antisym(occ_map(i), occ_map(j), occ_map(k), occ_map(l));
                }
            }
        }
    }

    let mut ooov = vec![0.0; no * no * no * nv];
    for i in 0..no {
        for j in 0..no {
            for k in 0..no {
                for a in 0..nv {
                    ooov[((i * no + j) * no + k) * nv + a] =
                        antisym(occ_map(i), occ_map(j), occ_map(k), virt_map(a));
                }
            }
        }
    }

    let mut oovv = vec![0.0; no * no * nv * nv];
    for i in 0..no {
        for j in 0..no {
            for a in 0..nv {
                for b in 0..nv {
                    oovv[((i * no + j) * nv + a) * nv + b] =
                        antisym(occ_map(i), occ_map(j), virt_map(a), virt_map(b));
                }
            }
        }
    }

    let mut ovov = vec![0.0; no * nv * no * nv];
    for i in 0..no {
        for a in 0..nv {
            for j in 0..no {
                for b in 0..nv {
                    ovov[((i * nv + a) * no + j) * nv + b] =
                        antisym(occ_map(i), virt_map(a), occ_map(j), virt_map(b));
                }
            }
        }
    }

    let mut ovvv = vec![0.0; no * nv * nv * nv];
    for i in 0..no {
        for a in 0..nv {
            for b in 0..nv {
                for c in 0..nv {
                    ovvv[((i * nv + a) * nv + b) * nv + c] =
                        antisym(occ_map(i), virt_map(a), virt_map(b), virt_map(c));
                }
            }
        }
    }

    let mut vvvv = vec![0.0; nv * nv * nv * nv];
    for a in 0..nv {
        for b in 0..nv {
            for c in 0..nv {
                for d in 0..nv {
                    vvvv[((a * nv + b) * nv + c) * nv + d] =
                        antisym(virt_map(a), virt_map(b), virt_map(c), virt_map(d));
                }
            }
        }
    }

    SpinEris {
        no,
        nv,
        oooo,
        ooov,
        oovv,
        ovov,
        ovvv,
        vvvv,
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_spin_ccsd(
    e_hf: f64,
    n_electrons: usize,
    eps_occ: &[f64],
    eps_virt: &[f64],
    eris: &SpinEris,
    include_triples: bool,
    max_iter: usize,
    tol: f64,
) -> Result<CcsdResult> {
    let no = eris.no;
    let nv = eris.nv;
    if no == 0 || nv == 0 {
        return Ok(CcsdResult {
            reference_energy_ha: e_hf,
            mp2_correlation_energy_ha: 0.0,
            ccsd_correlation_energy_ha: 0.0,
            triples_correction_ha: if include_triples { Some(0.0) } else { None },
            total_energy_ha: e_hf,
            t1_diagnostic: 0.0,
            max_t1_norm: 0.0,
            max_t2_norm: 0.0,
            converged: true,
            iterations: 0,
            n_occ_spin: no,
            n_virt_spin: nv,
        });
    }

    let mut t1 = vec![0.0; no * nv];
    let mut t2 = vec![0.0; no * no * nv * nv];
    let t2_idx =
        |i: usize, j: usize, a: usize, b: usize| -> usize { ((i * no + j) * nv + a) * nv + b };

    // Initial MP2 guess
    let mut e_mp2 = 0.0;
    for i in 0..no {
        for j in 0..no {
            for a in 0..nv {
                for b in 0..nv {
                    let denom = eps_occ[i] + eps_occ[j] - eps_virt[a] - eps_virt[b];
                    if denom.abs() < 1.0e-12 {
                        continue;
                    }
                    let g = eris.oovv(i, j, a, b);
                    let val = g / denom;
                    t2[t2_idx(i, j, a, b)] = val;
                    e_mp2 += 0.25 * g * val;
                }
            }
        }
    }

    // DIIS state
    const DIIS_MAX: usize = 8;
    let n_vec = t1.len() + t2.len();
    let mut diis_vecs: Vec<Vec<f64>> = Vec::with_capacity(DIIS_MAX);
    let mut diis_errs: Vec<Vec<f64>> = Vec::with_capacity(DIIS_MAX);

    let mut e_prev = e_mp2;
    let mut e_ccsd = e_mp2;
    let mut converged = false;
    let mut iters = 0;

    let mut r1 = vec![0.0; t1.len()];
    let mut r2 = vec![0.0; t2.len()];

    for it in 1..=max_iter {
        iters = it;
        ccsd_residuals(&t1, &t2, eps_occ, eps_virt, eris, &mut r1, &mut r2);

        let mut max_res = 0.0_f64;
        for &v in &r1 {
            max_res = max_res.max(v.abs());
        }
        for &v in &r2 {
            max_res = max_res.max(v.abs());
        }

        // Update amplitudes via Jacobi preconditioner
        let mut dt1 = vec![0.0; t1.len()];
        let mut dt2 = vec![0.0; t2.len()];
        for (i, &ei) in eps_occ.iter().enumerate().take(no) {
            for (a, &ea) in eps_virt.iter().enumerate().take(nv) {
                let d1 = ei - ea;
                let idx = i * nv + a;
                let step = if d1.abs() > 1.0e-12 {
                    r1[idx] / d1
                } else {
                    0.0
                };
                dt1[idx] = step;
                t1[idx] += step;
            }
        }
        for i in 0..no {
            for j in 0..no {
                for a in 0..nv {
                    for b in 0..nv {
                        let d2 = eps_occ[i] + eps_occ[j] - eps_virt[a] - eps_virt[b];
                        let idx = t2_idx(i, j, a, b);
                        let step = if d2.abs() > 1.0e-12 {
                            r2[idx] / d2
                        } else {
                            0.0
                        };
                        dt2[idx] = step;
                        t2[idx] += step;
                    }
                }
            }
        }

        // DIIS extrapolation on (t1, t2) with step error vector (dt1, dt2)
        if it >= 2 && n_vec > 0 {
            let mut vec_k = Vec::with_capacity(n_vec);
            vec_k.extend_from_slice(&t1);
            vec_k.extend_from_slice(&t2);
            let mut err_k = Vec::with_capacity(n_vec);
            err_k.extend_from_slice(&dt1);
            err_k.extend_from_slice(&dt2);

            if diis_vecs.len() == DIIS_MAX {
                diis_vecs.remove(0);
                diis_errs.remove(0);
            }
            diis_vecs.push(vec_k);
            diis_errs.push(err_k);

            if diis_vecs.len() >= 2
                && let Some(extr) = extrapolate_diis(&diis_vecs, &diis_errs)
            {
                let n_t1 = t1.len();
                t1.copy_from_slice(&extr[..n_t1]);
                t2.copy_from_slice(&extr[n_t1..]);
            }
        }

        e_ccsd = ccsd_correlation_energy(&t1, &t2, eris);
        let de = (e_ccsd - e_prev).abs();
        e_prev = e_ccsd;

        if max_res < tol && de < tol {
            converged = true;
            break;
        }
    }

    if !converged {
        return Err(EngineError::Numerical(format!(
            "CCSD failed to converge within {max_iter} iterations (last dE = {:.3e})",
            (e_ccsd - e_prev).abs()
        )));
    }

    let max_t1_norm = t1.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let max_t2_norm = t2.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let t1_sq: f64 = t1.iter().map(|&x| x * x).sum();
    let t1_diagnostic = if n_electrons > 0 {
        // Spin-orbital ||t1||^2 has twice spin components vs Lee-Taylor spatial convention:
        // ||t1_spin|| / sqrt(2 * n_elec) = ||t1_spatial|| / sqrt(n_elec)
        (t1_sq / (2.0 * n_electrons as f64)).sqrt()
    } else {
        0.0
    };

    let triples_correction_ha = if include_triples {
        Some(compute_perturbative_triples(
            &t1, &t2, eps_occ, eps_virt, eris,
        ))
    } else {
        None
    };

    let total_energy_ha = e_hf + e_ccsd + triples_correction_ha.unwrap_or(0.0);

    Ok(CcsdResult {
        reference_energy_ha: e_hf,
        mp2_correlation_energy_ha: e_mp2,
        ccsd_correlation_energy_ha: e_ccsd,
        triples_correction_ha,
        total_energy_ha,
        t1_diagnostic,
        max_t1_norm,
        max_t2_norm,
        converged,
        iterations: iters,
        n_occ_spin: no,
        n_virt_spin: nv,
    })
}

fn ccsd_correlation_energy(t1: &[f64], t2: &[f64], eris: &SpinEris) -> f64 {
    let no = eris.no;
    let nv = eris.nv;
    let mut e = 0.0;
    for i in 0..no {
        for j in 0..no {
            for a in 0..nv {
                for b in 0..nv {
                    let g = eris.oovv(i, j, a, b);
                    let tau = t2[((i * no + j) * nv + a) * nv + b]
                        + t1[i * nv + a] * t1[j * nv + b]
                        - t1[i * nv + b] * t1[j * nv + a];
                    e += 0.25 * g * tau;
                }
            }
        }
    }
    e
}

/// Exact Stanton-Gauss (1991) CCSD spin-orbital T1 and T2 residuals (excluding diagonal Fock term `f_aa - f_ii` only?
/// NO: WITH canonical diagonal `(eps_virt[a] - eps_occ[i]) t_i^a` and `(eps_a + eps_b - eps_i - eps_j) t_{ij}^{ab}`
/// included so R1 = 0, R2 = 0 at convergence!).
fn ccsd_residuals(
    t1: &[f64],
    t2: &[f64],
    eps_occ: &[f64],
    eps_virt: &[f64],
    eris: &SpinEris,
    r1: &mut [f64],
    r2: &mut [f64],
) {
    let no = eris.no;
    let nv = eris.nv;
    let t2_idx =
        |i: usize, j: usize, a: usize, b: usize| -> usize { ((i * no + j) * nv + a) * nv + b };

    // Build tau and tau_tilde
    let mut tau = vec![0.0; no * no * nv * nv];
    let mut tau_t = vec![0.0; no * no * nv * nv];
    for i in 0..no {
        for j in 0..no {
            for a in 0..nv {
                for b in 0..nv {
                    let idx = t2_idx(i, j, a, b);
                    let s1 = t1[i * nv + a] * t1[j * nv + b] - t1[i * nv + b] * t1[j * nv + a];
                    tau[idx] = t2[idx] + s1;
                    tau_t[idx] = t2[idx] + 0.5 * s1;
                }
            }
        }
    }

    // F_ae
    let mut f_ae = vec![0.0; nv * nv];
    for a in 0..nv {
        for e in 0..nv {
            let mut val = 0.0;
            for m in 0..no {
                for f in 0..nv {
                    val += t1[m * nv + f] * eris.ovvv(m, a, f, e);
                }
            }
            for m in 0..no {
                for n in 0..no {
                    for f in 0..nv {
                        val -= 0.5 * tau_t[t2_idx(m, n, a, f)] * eris.oovv(m, n, e, f);
                    }
                }
            }
            f_ae[a * nv + e] = val;
        }
    }

    // F_mi
    let mut f_mi = vec![0.0; no * no];
    for m in 0..no {
        for i in 0..no {
            let mut val = 0.0;
            for e in 0..nv {
                for n in 0..no {
                    val += t1[n * nv + e] * eris.ooov(m, n, i, e);
                }
            }
            for n in 0..no {
                for e in 0..nv {
                    for f in 0..nv {
                        val += 0.5 * tau_t[t2_idx(i, n, e, f)] * eris.oovv(m, n, e, f);
                    }
                }
            }
            f_mi[m * no + i] = val;
        }
    }

    // F_me
    let mut f_me = vec![0.0; no * nv];
    for m in 0..no {
        for e in 0..nv {
            let mut val = 0.0;
            for n in 0..no {
                for f in 0..nv {
                    val += t1[n * nv + f] * eris.oovv(m, n, e, f);
                }
            }
            f_me[m * nv + e] = val;
        }
    }

    // W_mnij
    let mut w_mnij = vec![0.0; no * no * no * no];
    for m in 0..no {
        for n in 0..no {
            for i in 0..no {
                for j in 0..no {
                    let mut val = eris.oooo(m, n, i, j);
                    for e in 0..nv {
                        val += t1[j * nv + e] * eris.ooov(m, n, i, e)
                            - t1[i * nv + e] * eris.ooov(m, n, j, e);
                    }
                    for e in 0..nv {
                        for f in 0..nv {
                            val += 0.25 * tau[t2_idx(i, j, e, f)] * eris.oovv(m, n, e, f);
                        }
                    }
                    w_mnij[((m * no + n) * no + i) * no + j] = val;
                }
            }
        }
    }

    // W_abef
    let mut w_abef = vec![0.0; nv * nv * nv * nv];
    for a in 0..nv {
        for b in 0..nv {
            for e in 0..nv {
                for f in 0..nv {
                    let mut val = eris.vvvv(a, b, e, f);
                    for m in 0..no {
                        // -<am||ef> = +<ma||ef> = +ovvv(m, a, e, f)
                        val += t1[m * nv + b] * eris.ovvv(m, a, e, f)
                            - t1[m * nv + a] * eris.ovvv(m, b, e, f);
                    }
                    for m in 0..no {
                        for n in 0..no {
                            val += 0.25 * tau[t2_idx(m, n, a, b)] * eris.oovv(m, n, e, f);
                        }
                    }
                    w_abef[((a * nv + b) * nv + e) * nv + f] = val;
                }
            }
        }
    }

    // W_mbej: <mb||ej> = -<mb||je> = -ovov(m, b, j, e)
    let mut w_mbej = vec![0.0; no * nv * nv * no];
    for m in 0..no {
        for b in 0..nv {
            for e in 0..nv {
                for j in 0..no {
                    let mut val = -eris.ovov(m, b, j, e);
                    for f in 0..nv {
                        val += t1[j * nv + f] * eris.ovvv(m, b, e, f);
                    }
                    for n in 0..no {
                        // <mn||ej> = -<mn||je> = -ooov(m, n, j, e)
                        val -= t1[n * nv + b] * (-eris.ooov(m, n, j, e));
                    }
                    for n in 0..no {
                        for f in 0..nv {
                            let fac =
                                0.5 * t2[t2_idx(j, n, f, b)] + t1[j * nv + f] * t1[n * nv + b];
                            val -= fac * eris.oovv(m, n, e, f);
                        }
                    }
                    w_mbej[((m * nv + b) * nv + e) * no + j] = val;
                }
            }
        }
    }

    // R1
    for i in 0..no {
        for a in 0..nv {
            let mut val = (eps_virt[a] - eps_occ[i]) * t1[i * nv + a];
            for e in 0..nv {
                val += t1[i * nv + e] * f_ae[a * nv + e];
            }
            for m in 0..no {
                val -= t1[m * nv + a] * f_mi[m * no + i];
            }
            for m in 0..no {
                for e in 0..nv {
                    val += t2[t2_idx(i, m, a, e)] * f_me[m * nv + e];
                }
            }
            for n in 0..no {
                for f in 0..nv {
                    val -= t1[n * nv + f] * eris.ovov(n, a, i, f);
                }
            }
            for m in 0..no {
                for e in 0..nv {
                    for f in 0..nv {
                        val -= 0.5 * t2[t2_idx(i, m, e, f)] * eris.ovvv(m, a, e, f);
                    }
                }
            }
            for m in 0..no {
                for n in 0..no {
                    for e in 0..nv {
                        // <nm||ei> = -<nm||ie> = -ooov(n, m, i, e)
                        val -= 0.5 * t2[t2_idx(m, n, a, e)] * (-eris.ooov(n, m, i, e));
                    }
                }
            }
            r1[i * nv + a] = val;
        }
    }

    // R2
    for i in 0..no {
        for j in 0..no {
            for a in 0..nv {
                for b in 0..nv {
                    let mut val = eris.oovv(i, j, a, b)
                        + (eps_virt[a] + eps_virt[b] - eps_occ[i] - eps_occ[j])
                            * t2[t2_idx(i, j, a, b)];

                    // P_(a,b) t_ij^ae (F_be - 0.5 sum_m t_m^b F_me)
                    for e in 0..nv {
                        let mut fb = f_ae[b * nv + e];
                        let mut fa = f_ae[a * nv + e];
                        for m in 0..no {
                            let fm = f_me[m * nv + e];
                            fb -= 0.5 * t1[m * nv + b] * fm;
                            fa -= 0.5 * t1[m * nv + a] * fm;
                        }
                        val += t2[t2_idx(i, j, a, e)] * fb - t2[t2_idx(i, j, b, e)] * fa;
                    }

                    // -P_(i,j) t_im^ab (F_mj + 0.5 sum_e t_j^e F_me)
                    for m in 0..no {
                        let mut fmj = f_mi[m * no + j];
                        let mut fmi_ = f_mi[m * no + i];
                        for e in 0..nv {
                            let fm = f_me[m * nv + e];
                            fmj += 0.5 * t1[j * nv + e] * fm;
                            fmi_ += 0.5 * t1[i * nv + e] * fm;
                        }
                        val -= t2[t2_idx(i, m, a, b)] * fmj - t2[t2_idx(j, m, a, b)] * fmi_;
                    }

                    // 0.5 sum_{mn} tau_mn^ab W_mnij
                    for m in 0..no {
                        for n in 0..no {
                            val += 0.5
                                * tau[t2_idx(m, n, a, b)]
                                * w_mnij[((m * no + n) * no + i) * no + j];
                        }
                    }

                    // 0.5 sum_{ef} tau_ij^ef W_abef
                    for e in 0..nv {
                        for f in 0..nv {
                            val += 0.5
                                * tau[t2_idx(i, j, e, f)]
                                * w_abef[((a * nv + b) * nv + e) * nv + f];
                        }
                    }

                    // P_(i,j) P_(a,b) sum_{me} (t_im^ae W_mbej - t_i^e t_m^a <mb||ej>)
                    for m in 0..no {
                        for e in 0..nv {
                            let w_bej = w_mbej[((m * nv + b) * nv + e) * no + j];
                            let w_aej = w_mbej[((m * nv + a) * nv + e) * no + j];
                            let w_bei = w_mbej[((m * nv + b) * nv + e) * no + i];
                            let w_aei = w_mbej[((m * nv + a) * nv + e) * no + i];

                            let g_bej = -eris.ovov(m, b, j, e);
                            let g_aej = -eris.ovov(m, a, j, e);
                            let g_bei = -eris.ovov(m, b, i, e);
                            let g_aei = -eris.ovov(m, a, i, e);

                            val += t2[t2_idx(i, m, a, e)] * w_bej
                                - t1[i * nv + e] * t1[m * nv + a] * g_bej;
                            val -= t2[t2_idx(i, m, b, e)] * w_aej
                                - t1[i * nv + e] * t1[m * nv + b] * g_aej;
                            val -= t2[t2_idx(j, m, a, e)] * w_bei
                                - t1[j * nv + e] * t1[m * nv + a] * g_bei;
                            val += t2[t2_idx(j, m, b, e)] * w_aei
                                - t1[j * nv + e] * t1[m * nv + b] * g_aei;
                        }
                    }

                    // P_(i,j) sum_e t_i^e <ab||ej> = P_(i,j) sum_e t_i^e (-ovvv(j, e, a, b))
                    for e in 0..nv {
                        val += t1[i * nv + e] * (-eris.ovvv(j, e, a, b))
                            - t1[j * nv + e] * (-eris.ovvv(i, e, a, b));
                    }

                    // -P_(a,b) sum_m t_m^a <mb||ij> = -P_(a,b) sum_m t_m^a ooov(i, j, m, b)
                    for m in 0..no {
                        val -= t1[m * nv + a] * eris.ooov(i, j, m, b)
                            - t1[m * nv + b] * eris.ooov(i, j, m, a);
                    }

                    r2[t2_idx(i, j, a, b)] = val;
                }
            }
        }
    }
}

/// Perturbative triples correction `E_(T)` using Raghavachari (1989) in `O(1)` memory.
fn compute_perturbative_triples(
    t1: &[f64],
    t2: &[f64],
    eps_occ: &[f64],
    eps_virt: &[f64],
    eris: &SpinEris,
) -> f64 {
    let no = eris.no;
    let nv = eris.nv;
    if no < 3 || nv < 3 {
        return 0.0;
    }
    let t2_idx =
        |i: usize, j: usize, a: usize, b: usize| -> usize { ((i * no + j) * nv + a) * nv + b };

    let mut e_t = 0.0;
    for i in 0..no {
        for j in (i + 1)..no {
            for k in (j + 1)..no {
                let e_ijk = eps_occ[i] + eps_occ[j] + eps_occ[k];
                let occ_cyc = [(i, j, k), (j, k, i), (k, i, j)];
                for a in 0..nv {
                    for b in (a + 1)..nv {
                        for c in (b + 1)..nv {
                            let d3 = e_ijk - eps_virt[a] - eps_virt[b] - eps_virt[c];
                            if d3.abs() < 1.0e-14 {
                                continue;
                            }
                            let virt_cyc = [(a, b, c), (b, c, a), (c, a, b)];
                            let mut tc = 0.0;
                            let mut td = 0.0;
                            for &(p, q, r) in &occ_cyc {
                                for &(x, y, z) in &virt_cyc {
                                    // t_1: sum_e t_{pq}^{xe} <yz||er> = sum_e t_{pq}^{xe} (-ovvv(r, e, y, z))
                                    for e in 0..nv {
                                        tc += t2[t2_idx(p, q, x, e)] * (-eris.ovvv(r, e, y, z));
                                    }
                                    // -t_2: - sum_m t_{pm}^{xy} <mz||qr> = - sum_m t_{pm}^{xy} ooov(q, r, m, z)
                                    for m in 0..no {
                                        tc -= t2[t2_idx(p, m, x, y)] * eris.ooov(q, r, m, z);
                                    }
                                    // disconnected: t_p^x <yz||qr> = t_p^x oovv(q, r, y, z)
                                    td += t1[p * nv + x] * eris.oovv(q, r, y, z);
                                }
                            }
                            e_t += tc * (tc + td) / d3;
                        }
                    }
                }
            }
        }
    }
    e_t
}

fn extrapolate_diis(vecs: &[Vec<f64>], errs: &[Vec<f64>]) -> Option<Vec<f64>> {
    let m = vecs.len();
    if m < 2 {
        return None;
    }
    let mut b_mat = Matrix64::zeros(m + 1, m + 1);
    let mut rhs = Matrix64::zeros(m + 1, 1);
    for i in 0..m {
        b_mat.set(i, m, -1.0);
        b_mat.set(m, i, -1.0);
        for j in 0..=i {
            let mut dot = 0.0;
            for k in 0..errs[i].len() {
                dot += errs[i][k] * errs[j][k];
            }
            b_mat.set(i, j, dot);
            b_mat.set(j, i, dot);
        }
        b_mat.set(i, i, b_mat.get(i, i) + 1.0e-12);
    }
    rhs.set(m, 0, -1.0);

    let sol = b_mat.solve_linear(&rhs).ok()?;
    let n = vecs[0].len();
    let mut out = vec![0.0; n];
    for (i, vec_i) in vecs.iter().enumerate().take(m) {
        let w = sol.get(i, 0);
        if !w.is_finite() {
            return None;
        }
        for (dst, &src) in out.iter_mut().zip(vec_i) {
            *dst += w * src;
        }
    }
    Some(out)
}
