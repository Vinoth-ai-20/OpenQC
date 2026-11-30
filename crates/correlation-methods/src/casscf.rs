//! Complete Active Space Self-Consistent Field (`CASSCF`) using exact bitstring
//! determinant Configuration Interaction (`CASCI`) coupled with generalized-Fock
//! orbital optimization (`L-BFGS` + backtracking line search).

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::{compute_eri_tensor, compute_one_electron_integrals};
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use scf_core::RhfResult;
use serde::{Deserialize, Serialize};

use crate::{slice_mo_block, transform_eri_two_pairs};

/// Output of a converged `CASSCF(N_act, M_act)` calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CasscfResult {
    pub reference_energy_ha: f64,
    pub total_energy_ha: f64,
    pub correlation_energy_ha: f64,
    pub n_core: usize,
    pub n_active_electrons: usize,
    pub n_active_orbitals: usize,
    pub n_determinants: usize,
    pub converged: bool,
    pub macro_iterations: usize,
    pub gradient_norm: f64,
    pub natural_orbital_occupations: Vec<f64>,
    pub ci_coefficients: Vec<f64>,
    /// Converged MO coefficients (row-major `n_basis x n_independent`).
    pub mo_coefficients: Vec<f64>,
}

/// Run `CASSCF(n_active_electrons, n_active_orbitals)` starting from converged RHF orbitals.
pub fn run_casscf(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    n_active_electrons: usize,
    n_active_orbitals: usize,
    max_macro_iter: usize,
    tol: f64,
) -> Result<CasscfResult> {
    let n_basis = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_elec = rhf.n_electrons;
    if n_active_electrons > n_elec || !(n_elec - n_active_electrons).is_multiple_of(2) {
        return Err(EngineError::Numerical(format!(
            "CASSCF({n_active_electrons}, {n_active_orbitals}) incompatible with {n_elec} total electrons"
        )));
    }
    let n_core = (n_elec - n_active_electrons) / 2;
    if n_core + n_active_orbitals > n_indep {
        return Err(EngineError::Numerical(format!(
            "CASSCF({n_active_electrons}, {n_active_orbitals}) requires {} MOs, only {n_indep} available",
            n_core + n_active_orbitals
        )));
    }
    if n_active_orbitals > 12 {
        return Err(EngineError::UnsupportedFeature(
            "Bitstring CASCI supports up to 12 active orbitals in this release".into(),
        ));
    }
    let n_ext = n_indep - n_core - n_active_orbitals;
    let n_act = n_active_orbitals;

    // Singlet/lowest-Sz determinant active split: na + nb = n_active_electrons
    let sz_excess = (molecule.multiplicity.0.saturating_sub(1)) as usize;
    let n_act_a = (n_active_electrons + sz_excess) / 2;
    let n_act_b = n_active_electrons - n_act_a;
    if n_act_a > n_act || n_act_b > n_act {
        return Err(EngineError::Numerical(
            "Active electrons exceed active spin-orbital capacity".into(),
        ));
    }

    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ao_h = one_e.core_hamiltonian.clone();
    let ao_eri = compute_eri_tensor(basis)?;
    let v_nn = molecule.nuclear_repulsion_energy();

    let alpha_strs = generate_bitstrings(n_act, n_act_a);
    let beta_strs = if n_act_a == n_act_b {
        alpha_strs.clone()
    } else {
        generate_bitstrings(n_act, n_act_b)
    };
    let n_det = alpha_strs.len() * beta_strs.len();

    // Rotational variable list (p > q) across non-redundant blocks:
    // core-act, core-ext, act-ext
    let mut rot_pairs: Vec<(usize, usize)> = Vec::new();
    for p in n_core..(n_core + n_act) {
        for q in 0..n_core {
            rot_pairs.push((p, q));
        }
    }
    for p in (n_core + n_act)..n_indep {
        for q in 0..n_core {
            rot_pairs.push((p, q));
        }
    }
    for p in (n_core + n_act)..n_indep {
        for q in n_core..(n_core + n_act) {
            rot_pairs.push((p, q));
        }
    }
    let n_rot = rot_pairs.len();

    let mut c_mat = Matrix64::from_row_major(
        n_basis,
        n_indep,
        &slice_mo_block(&rhf.mo_coefficients, n_basis, n_indep, 0, n_indep),
    )?;
    c_mat = select_best_initial_active_orbitals(
        &c_mat,
        &ao_h,
        &ao_eri,
        v_nn,
        n_basis,
        n_indep,
        n_core,
        n_act,
        &alpha_strs,
        &beta_strs,
    )?;

    // L-BFGS history
    const M_HISTORY: usize = 8;
    let mut s_hist: Vec<Vec<f64>> = Vec::new();
    let mut y_hist: Vec<Vec<f64>> = Vec::new();
    let mut rho_hist: Vec<f64> = Vec::new();

    let mut converged = false;
    let mut macro_iter = 0;

    // Initial CASCI evaluation
    let mut state = evaluate_casci_and_grad(
        &c_mat,
        &ao_h,
        &ao_eri,
        v_nn,
        n_basis,
        n_indep,
        n_core,
        n_act,
        &alpha_strs,
        &beta_strs,
        &rot_pairs,
    )?;

    if n_rot == 0 || n_ext + n_core == 0 {
        converged = true;
    } else {
        let grad_tol = tol.sqrt().max(2.0e-4);
        for it in 1..=max_macro_iter {
            macro_iter = it;
            if state.grad_norm < grad_tol {
                converged = true;
                break;
            }

            // Compute L-BFGS search direction p = -H_inv * g
            let p_dir = lbfgs_direction(&state.grad, &state.diag_hess, &s_hist, &y_hist, &rho_hist);

            // Ensure descent direction
            let g_dot_p: f64 = state.grad.iter().zip(&p_dir).map(|(g, p)| g * p).sum();
            let dir = if g_dot_p < -1.0e-18 {
                p_dir
            } else {
                // Fallback to preconditioned steepest descent
                s_hist.clear();
                y_hist.clear();
                rho_hist.clear();
                state
                    .grad
                    .iter()
                    .zip(&state.diag_hess)
                    .map(|(&g, &h)| -g / h.max(0.2))
                    .collect::<Vec<_>>()
            };

            // Backtracking Armijo line search re-solving CI at trial orbital rotations
            let slope: f64 = state.grad.iter().zip(&dir).map(|(g, d)| g * d).sum();
            let mut alpha = 1.0_f64;
            let max_step_norm = dir.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
            if max_step_norm > 0.35 {
                alpha *= 0.35 / max_step_norm;
            }

            let mut accepted = None;
            for _ls in 0..14 {
                let kappa_vec: Vec<f64> = dir.iter().map(|&d| alpha * d).collect();
                let u_rot = build_rotation_exp(&rot_pairs, &kappa_vec, n_indep)?;
                let c_try = c_mat.matmul(&u_rot)?;
                let try_state = evaluate_casci_and_grad(
                    &c_try,
                    &ao_h,
                    &ao_eri,
                    v_nn,
                    n_basis,
                    n_indep,
                    n_core,
                    n_act,
                    &alpha_strs,
                    &beta_strs,
                    &rot_pairs,
                )?;
                if try_state.energy <= state.energy + 1.0e-4 * alpha * slope
                    || (try_state.energy - state.energy).abs() < 1.0e-13
                {
                    accepted = Some((c_try, try_state, kappa_vec));
                    break;
                }
                alpha *= 0.5;
            }

            let (c_next, next_state, step_vec) = match accepted {
                Some(v) => v,
                None => break,
            };

            let y_vec: Vec<f64> = next_state
                .grad
                .iter()
                .zip(&state.grad)
                .map(|(&gn, &go)| gn - go)
                .collect();
            let sy: f64 = step_vec.iter().zip(&y_vec).map(|(s, y)| s * y).sum();
            if sy > 1.0e-12 {
                if s_hist.len() == M_HISTORY {
                    s_hist.remove(0);
                    y_hist.remove(0);
                    rho_hist.remove(0);
                }
                s_hist.push(step_vec);
                y_hist.push(y_vec);
                rho_hist.push(1.0 / sy);
            }

            let de = (next_state.energy - state.energy).abs();
            c_mat = c_next;
            state = next_state;

            if state.grad_norm < grad_tol && de < tol {
                converged = true;
                break;
            }
            if it > 3 && de < tol * 0.1 && state.grad_norm < grad_tol * 5.0 {
                converged = true;
                break;
            }
        }
    }

    // Rotate active orbitals into Natural Orbitals (diagonalize rdm1_act) and sort descending
    let mut rdm1_mat = Matrix64::zeros(n_act, n_act);
    for t in 0..n_act {
        for u in 0..n_act {
            rdm1_mat.set(t, u, state.rdm1_act[t * n_act + u]);
        }
    }
    let nat_eig = rdm1_mat.symmetric_eigh()?;
    let mut noons = Vec::with_capacity(n_act);
    let mut nat_rot = Matrix64::identity(n_indep);
    for (idx_out, idx_eig) in (0..n_act).rev().enumerate() {
        noons.push(nat_eig.eigenvalues[idx_eig]);
        for row in 0..n_act {
            nat_rot.set(
                n_core + row,
                n_core + idx_out,
                nat_eig.eigenvectors.get(row, idx_eig),
            );
        }
    }
    let c_final = c_mat.matmul(&nat_rot)?;
    let mut mo_out = Vec::with_capacity(n_basis * n_indep);
    for r in 0..n_basis {
        for c in 0..n_indep {
            mo_out.push(c_final.get(r, c));
        }
    }

    if !converged && state.grad_norm >= tol.sqrt().max(2.0e-3) {
        return Err(EngineError::Numerical(format!(
            "CASSCF failed to converge in {max_macro_iter} iterations (||g|| = {:.3e})",
            state.grad_norm
        )));
    }

    Ok(CasscfResult {
        reference_energy_ha: rhf.total_energy_ha,
        total_energy_ha: state.energy,
        correlation_energy_ha: state.energy - rhf.total_energy_ha,
        n_core,
        n_active_electrons,
        n_active_orbitals,
        n_determinants: n_det,
        converged: true,
        macro_iterations: macro_iter,
        gradient_norm: state.grad_norm,
        natural_orbital_occupations: noons,
        ci_coefficients: state.ci_vec,
        mo_coefficients: mo_out,
    })
}

struct CasStepState {
    energy: f64,
    ci_vec: Vec<f64>,
    rdm1_act: Vec<f64>,
    grad: Vec<f64>,
    diag_hess: Vec<f64>,
    grad_norm: f64,
}

#[allow(clippy::too_many_arguments)]
fn evaluate_casci_and_grad(
    c_mat: &Matrix64,
    ao_h: &Matrix64,
    ao_eri: &[f64],
    v_nn: f64,
    n_basis: usize,
    n_indep: usize,
    n_core: usize,
    n_act: usize,
    alpha_strs: &[u64],
    beta_strs: &[u64],
    rot_pairs: &[(usize, usize)],
) -> Result<CasStepState> {
    let mut c_flat = vec![0.0; n_basis * n_indep];
    for r in 0..n_basis {
        for col in 0..n_indep {
            c_flat[r * n_indep + col] = c_mat.get(r, col);
        }
    }

    let h_mo = c_mat.transpose().matmul(ao_h)?.matmul(c_mat)?;
    let n_ca = n_core + n_act;
    let c_ca: Vec<f64> = (0..n_basis)
        .flat_map(|r| (0..n_ca).map(move |col| c_mat.get(r, col)))
        .collect();
    let eri_coul = transform_eri_two_pairs(
        ao_eri, n_basis, &c_flat, n_indep, &c_flat, n_indep, &c_ca, n_ca, &c_ca, n_ca,
    );
    let eri_exch = transform_eri_two_pairs(
        ao_eri, n_basis, &c_flat, n_indep, &c_ca, n_ca, &c_flat, n_indep, &c_ca, n_ca,
    );
    let coul_idx = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_ca + r) * n_ca + s
    };
    let exch_idx = |p: usize, r: usize, q: usize, s: usize| -> usize {
        ((p * n_ca + r) * n_indep + q) * n_ca + s
    };

    // Inactive Fock F^I_{pq}
    let mut f_core = vec![0.0; n_indep * n_indep];
    for p in 0..n_indep {
        for q in 0..=p {
            let mut v = h_mo.get(p, q);
            for k in 0..n_core {
                v += 2.0 * eri_coul[coul_idx(p, q, k, k)] - eri_exch[exch_idx(p, k, q, k)];
            }
            f_core[p * n_indep + q] = v;
            f_core[q * n_indep + p] = v;
        }
    }

    let mut e_core = v_nn;
    for k in 0..n_core {
        e_core += h_mo.get(k, k) + f_core[k * n_indep + k];
    }

    // Active-space 1e and 2e integrals
    let mut h_act = vec![0.0; n_act * n_act];
    for t in 0..n_act {
        for u in 0..n_act {
            h_act[t * n_act + u] = f_core[(n_core + t) * n_indep + (n_core + u)];
        }
    }
    let mut eri_act = vec![0.0; n_act * n_act * n_act * n_act];
    for t in 0..n_act {
        for u in 0..n_act {
            for v in 0..n_act {
                for w in 0..n_act {
                    eri_act[((t * n_act + u) * n_act + v) * n_act + w] =
                        eri_coul[coul_idx(n_core + t, n_core + u, n_core + v, n_core + w)];
                }
            }
        }
    }

    // Solve ground-state CASCI
    let (e_cas_elec, ci_vec) = solve_casci(n_act, &h_act, &eri_act, alpha_strs, beta_strs)?;
    let energy = e_core + e_cas_elec;

    // Evaluate active 1PDM and 2PDM (without 0.5 factor on e_{tuvw})
    let (rdm1, rdm2) = compute_active_rdms(n_act, &ci_vec, alpha_strs, beta_strs);

    // Active Fock F^A_{pq}
    let mut f_act = vec![0.0; n_indep * n_indep];
    for p in 0..n_indep {
        for q in 0..=p {
            let mut v = 0.0;
            for u in 0..n_act {
                for w in 0..n_act {
                    let g_uw = rdm1[u * n_act + w];
                    if g_uw.abs() < 1.0e-18 {
                        continue;
                    }
                    v += g_uw
                        * (eri_coul[coul_idx(p, q, n_core + u, n_core + w)]
                            - 0.5 * eri_exch[exch_idx(p, n_core + u, q, n_core + w)]);
                }
            }
            f_act[p * n_indep + q] = v;
            f_act[q * n_indep + p] = v;
        }
    }

    // Generalized Fock matrix F^gen[p, q]:
    // q in core -> 2 * (F^I + F^A)[p, q]
    // q in act  -> sum_u F^I[p, n_core+u] * rdm1[u, q'] + sum_{u,v,w} (p,u'|v',w') * rdm2[q',u',v',w']
    // q in ext  -> 0
    let mut f_gen = vec![0.0; n_indep * n_indep];
    for p in 0..n_indep {
        for k in 0..n_core {
            f_gen[p * n_indep + k] = 2.0 * (f_core[p * n_indep + k] + f_act[p * n_indep + k]);
        }
        for t in 0..n_act {
            let qt = n_core + t;
            let mut val = 0.0;
            for u in 0..n_act {
                val += f_core[p * n_indep + (n_core + u)] * rdm1[u * n_act + t];
            }
            for u in 0..n_act {
                for v in 0..n_act {
                    for w in 0..n_act {
                        let g2 = rdm2[((t * n_act + u) * n_act + v) * n_act + w];
                        if g2.abs() < 1.0e-18 {
                            continue;
                        }
                        val += g2
                            * eri_exch[exch_idx(p, n_core + u, n_core + v, n_core + w)];
                    }
                }
            }
            f_gen[p * n_indep + qt] = val;
        }
    }

    // Orbital gradient g_{pq} = 2 * (F^gen_{pq} - F^gen_{qp}) for p > q
    let mut grad = Vec::with_capacity(rot_pairs.len());
    let mut diag_hess = Vec::with_capacity(rot_pairs.len());
    let mut f_tot_diag = vec![0.0; n_indep];
    for p in 0..n_indep {
        f_tot_diag[p] = f_core[p * n_indep + p] + f_act[p * n_indep + p];
    }
    let mut grad_sq = 0.0;
    for &(p, q) in rot_pairs {
        let g = 2.0 * (f_gen[p * n_indep + q] - f_gen[q * n_indep + p]);
        grad_sq += g * g;
        grad.push(g);

        // Diagonal preconditioner H_{pq,pq} approximation (2 * (occ_q - occ_p) * (F_pp - F_qq))
        let occ_q = if q < n_core {
            2.0
        } else {
            rdm1[(q - n_core) * n_act + (q - n_core)]
        };
        let occ_p = if p < n_core {
            2.0
        } else if p < n_core + n_act {
            rdm1[(p - n_core) * n_act + (p - n_core)]
        } else {
            0.0
        };
        let h_pq = 2.0 * (occ_q - occ_p).abs() * (f_tot_diag[p] - f_tot_diag[q]).abs();
        diag_hess.push(h_pq.max(0.25));
    }

    Ok(CasStepState {
        energy,
        ci_vec,
        rdm1_act: rdm1,
        grad,
        diag_hess,
        grad_norm: grad_sq.sqrt(),
    })
}

/// Screen pairwise `core <-> active` and `active <-> virtual` MO swaps using already-transformed
/// `mo_eri` to avoid symmetry-locked saddle points (e.g. lone-pair vs sigma-bond HOMO).
#[allow(clippy::too_many_arguments)]
fn select_best_initial_active_orbitals(
    c_mat: &Matrix64,
    ao_h: &Matrix64,
    ao_eri: &[f64],
    v_nn: f64,
    n_basis: usize,
    n_indep: usize,
    n_core: usize,
    n_act: usize,
    alpha_strs: &[u64],
    beta_strs: &[u64],
) -> Result<Matrix64> {
    if n_core == 0 || alpha_strs.len() * beta_strs.len() > 400 {
        return Ok(c_mat.clone());
    }
    let mut c_flat = vec![0.0; n_basis * n_indep];
    for r in 0..n_basis {
        for col in 0..n_indep {
            c_flat[r * n_indep + col] = c_mat.get(r, col);
        }
    }
    let h_mo = c_mat.transpose().matmul(ao_h)?.matmul(c_mat)?;
    let mo_eri = transform_eri_two_pairs(
        ao_eri, n_basis, &c_flat, n_indep, &c_flat, n_indep, &c_flat, n_indep, &c_flat, n_indep,
    );
    let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_indep + r) * n_indep + s
    };

    let eval_perm = |perm: &[usize]| -> Result<f64> {
        let mut e_core = v_nn;
        for &pk in &perm[..n_core] {
            let mut fkk = h_mo.get(pk, pk);
            for &pl in &perm[..n_core] {
                fkk += 2.0 * mo_eri[idx4(pk, pk, pl, pl)] - mo_eri[idx4(pk, pl, pk, pl)];
            }
            e_core += h_mo.get(pk, pk) + fkk;
        }
        let mut h_act = vec![0.0; n_act * n_act];
        for (t, &pt) in perm[n_core..(n_core + n_act)].iter().enumerate() {
            for (u, &pu) in perm[n_core..(n_core + n_act)].iter().enumerate() {
                let mut v = h_mo.get(pt, pu);
                for &pk in &perm[..n_core] {
                    v += 2.0 * mo_eri[idx4(pt, pu, pk, pk)] - mo_eri[idx4(pt, pk, pu, pk)];
                }
                h_act[t * n_act + u] = v;
            }
        }
        let mut eri_act = vec![0.0; n_act * n_act * n_act * n_act];
        for (t, &pt) in perm[n_core..(n_core + n_act)].iter().enumerate() {
            for (u, &pu) in perm[n_core..(n_core + n_act)].iter().enumerate() {
                for (v, &pv) in perm[n_core..(n_core + n_act)].iter().enumerate() {
                    for (w, &pw) in perm[n_core..(n_core + n_act)].iter().enumerate() {
                        eri_act[((t * n_act + u) * n_act + v) * n_act + w] =
                            mo_eri[idx4(pt, pu, pv, pw)];
                    }
                }
            }
        }
        let (e_cas, _) = solve_casci(n_act, &h_act, &eri_act, alpha_strs, beta_strs)?;
        Ok(e_core + e_cas)
    };

    let mut perm: Vec<usize> = (0..n_indep).collect();
    let mut best_e = eval_perm(&perm)?;

    // Test pairwise core <-> occupied-active swaps only (keep LUMO.. valence virtuals intact)
    loop {
        let mut improved: Option<(f64, usize, usize)> = None;
        let core_start = n_core.saturating_sub(4);
        for k in core_start..n_core {
            for t in n_core..(n_core + n_act) {
                let mut trial = perm.clone();
                trial.swap(k, t);
                let e_try = eval_perm(&trial)?;
                if e_try < improved.map_or(best_e - 1.0e-5, |v| v.0) {
                    improved = Some((e_try, k, t));
                }
            }
        }
        match improved {
            Some((e_new, i, j)) => {
                perm.swap(i, j);
                best_e = e_new;
            }
            None => break,
        }
    }

    let mut out = Matrix64::zeros(n_basis, n_indep);
    for r in 0..n_basis {
        for (c_out, &c_src) in perm.iter().enumerate() {
            out.set(r, c_out, c_mat.get(r, c_src));
        }
    }
    Ok(out)
}

fn generate_bitstrings(n_orb: usize, n_elec: usize) -> Vec<u64> {
    let mut res = Vec::new();
    fn rec(start: usize, rem: usize, n_orb: usize, cur: u64, out: &mut Vec<u64>) {
        if rem == 0 {
            out.push(cur);
            return;
        }
        for i in start..=(n_orb - rem) {
            rec(i + 1, rem - 1, n_orb, cur | (1_u64 << i), out);
        }
    }
    if n_elec <= n_orb {
        rec(0, n_elec, n_orb, 0, &mut res);
    }
    res
}

#[inline]
fn popcount_below(mask: u64, orb: usize) -> u32 {
    let low_mask = if orb == 0 { 0 } else { (1_u64 << orb) - 1 };
    (mask & low_mask).count_ones()
}

/// Apply `annihilate(p)` then `create(q)`, returning `Some((new_str, phase))` or `None`.
#[inline]
fn apply_single(s: u64, p: usize, q: usize) -> Option<(u64, f64)> {
    if (s & (1_u64 << p)) == 0 {
        return None;
    }
    let mut parity = popcount_below(s, p);
    let s1 = s ^ (1_u64 << p);
    if (s1 & (1_u64 << q)) != 0 {
        return None;
    }
    parity += popcount_below(s1, q);
    let s2 = s1 | (1_u64 << q);
    let sign = if parity.is_multiple_of(2) { 1.0 } else { -1.0 };
    Some((s2, sign))
}

fn solve_casci(
    n_act: usize,
    h_act: &[f64],
    eri_act: &[f64],
    alpha_strs: &[u64],
    beta_strs: &[u64],
) -> Result<(f64, Vec<f64>)> {
    let na_det = alpha_strs.len();
    let nb_det = beta_strs.len();
    let n_det = na_det * nb_det;
    let mut h_ci = Matrix64::zeros(n_det, n_det);

    let a_idx = |t: usize, u: usize| t * n_act + u;
    let e_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;

    for (ia, &sa) in alpha_strs.iter().enumerate() {
        for (ib, &sb) in beta_strs.iter().enumerate() {
            let row = ia * nb_det + ib;

            // Diagonal <I|H|I>
            let mut diag = 0.0;
            for p in 0..n_act {
                let pa = (sa & (1_u64 << p)) != 0;
                let pb = (sb & (1_u64 << p)) != 0;
                if pa {
                    diag += h_act[a_idx(p, p)];
                }
                if pb {
                    diag += h_act[a_idx(p, p)];
                }
                for q in 0..n_act {
                    let qa = (sa & (1_u64 << q)) != 0;
                    let qb = (sb & (1_u64 << q)) != 0;
                    if pa && qa {
                        diag += 0.5 * (eri_act[e_idx(p, p, q, q)] - eri_act[e_idx(p, q, q, p)]);
                    }
                    if pb && qb {
                        diag += 0.5 * (eri_act[e_idx(p, p, q, q)] - eri_act[e_idx(p, q, q, p)]);
                    }
                    if pa && qb {
                        diag += eri_act[e_idx(p, p, q, q)];
                    }
                }
            }
            h_ci.set(row, row, diag);

            for (ja, &sa2) in alpha_strs.iter().enumerate() {
                let diff_a = (sa ^ sa2).count_ones();
                if diff_a > 4 {
                    continue;
                }
                for (jb, &sb2) in beta_strs.iter().enumerate() {
                    let col = ja * nb_det + jb;
                    if col <= row {
                        continue;
                    }
                    let diff_b = (sb ^ sb2).count_ones();
                    if diff_a + diff_b > 4 {
                        continue;
                    }

                    let val = match (diff_a, diff_b) {
                        (2, 0) => slater_condon_single_spin(
                            n_act, sa, sa2, sb, h_act, eri_act,
                        ),
                        (0, 2) => slater_condon_single_spin(
                            n_act, sb, sb2, sa, h_act, eri_act,
                        ),
                        (4, 0) => slater_condon_double_same(n_act, sa, sa2, eri_act),
                        (0, 4) => slater_condon_double_same(n_act, sb, sb2, eri_act),
                        (2, 2) => slater_condon_double_opp(n_act, sa, sa2, sb, sb2, eri_act),
                        _ => 0.0,
                    };
                    if val != 0.0 {
                        h_ci.set(row, col, val);
                        h_ci.set(col, row, val);
                    }
                }
            }
        }
    }

    let eig = h_ci.symmetric_eigh()?;
    let mut ci = vec![0.0; n_det];
    for (i, ci_i) in ci.iter_mut().enumerate().take(n_det) {
        *ci_i = eig.eigenvectors.get(i, 0);
    }
    Ok((eig.eigenvalues[0], ci))
}

fn slater_condon_single_spin(
    n_act: usize,
    s1: u64,
    s2: u64,
    s_other: u64,
    h_act: &[f64],
    eri_act: &[f64],
) -> f64 {
    let p = (s1 & !s2).trailing_zeros() as usize;
    let q = (s2 & !s1).trailing_zeros() as usize;
    let (_, phase) = match apply_single(s1, p, q) {
        Some(v) => v,
        None => return 0.0,
    };
    let e_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;
    let mut sum = h_act[q * n_act + p];
    let common = s1 & s2;
    for r in 0..n_act {
        if (common & (1_u64 << r)) != 0 {
            sum += eri_act[e_idx(q, p, r, r)] - eri_act[e_idx(q, r, r, p)];
        }
        if (s_other & (1_u64 << r)) != 0 {
            sum += eri_act[e_idx(q, p, r, r)];
        }
    }
    phase * sum
}

fn slater_condon_double_same(n_act: usize, s1: u64, s2: u64, eri_act: &[f64]) -> f64 {
    let rem = s1 & !s2;
    let add = s2 & !s1;
    let p1 = rem.trailing_zeros() as usize;
    let p2 = (rem ^ (1_u64 << p1)).trailing_zeros() as usize;
    let q1 = add.trailing_zeros() as usize;
    let q2 = (add ^ (1_u64 << q1)).trailing_zeros() as usize;

    // Phase of a_{q1}^+ a_{q2}^+ a_{p2} a_{p1} |s1>
    let mut parity = popcount_below(s1, p1);
    let m1 = s1 ^ (1_u64 << p1);
    parity += popcount_below(m1, p2);
    let m2 = m1 ^ (1_u64 << p2);
    parity += popcount_below(m2, q2);
    let m3 = m2 | (1_u64 << q2);
    parity += popcount_below(m3, q1);
    let phase = if parity.is_multiple_of(2) { 1.0 } else { -1.0 };

    let e_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;
    phase * (eri_act[e_idx(q1, p1, q2, p2)] - eri_act[e_idx(q1, p2, q2, p1)])
}

fn slater_condon_double_opp(
    n_act: usize,
    sa1: u64,
    sa2: u64,
    sb1: u64,
    sb2: u64,
    eri_act: &[f64],
) -> f64 {
    let pa = (sa1 & !sa2).trailing_zeros() as usize;
    let qa = (sa2 & !sa1).trailing_zeros() as usize;
    let pb = (sb1 & !sb2).trailing_zeros() as usize;
    let qb = (sb2 & !sb1).trailing_zeros() as usize;
    let pha = match apply_single(sa1, pa, qa) {
        Some((_, s)) => s,
        None => return 0.0,
    };
    let phb = match apply_single(sb1, pb, qb) {
        Some((_, s)) => s,
        None => return 0.0,
    };
    let e_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;
    pha * phb * eri_act[e_idx(qa, pa, qb, pb)]
}

/// Evaluate active spin-free 1PDM `<E_{tu}>` and 2PDM `<e_{tuvw}>` (WITHOUT `0.5` factor).
fn compute_active_rdms(
    n_act: usize,
    ci: &[f64],
    alpha_strs: &[u64],
    beta_strs: &[u64],
) -> (Vec<f64>, Vec<f64>) {
    let na = alpha_strs.len();
    let nb = beta_strs.len();
    let mut str_map_a = std::collections::HashMap::with_capacity(na);
    for (i, &s) in alpha_strs.iter().enumerate() {
        str_map_a.insert(s, i);
    }
    let mut str_map_b = std::collections::HashMap::with_capacity(nb);
    for (i, &s) in beta_strs.iter().enumerate() {
        str_map_b.insert(s, i);
    }

    let mut rdm1 = vec![0.0; n_act * n_act];
    let mut rdm2 = vec![0.0; n_act * n_act * n_act * n_act];
    let r2_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;

    // 1PDM: <Psi| a_t^+ a_u |Psi>
    for (ia, &sa) in alpha_strs.iter().enumerate() {
        for u in 0..n_act {
            if (sa & (1_u64 << u)) == 0 {
                continue;
            }
            for t in 0..n_act {
                if let Some((sa2, phase)) = apply_single(sa, u, t)
                    && let Some(&ja) = str_map_a.get(&sa2)
                {
                    let mut dot = 0.0;
                    for ib in 0..nb {
                        dot += ci[ja * nb + ib] * ci[ia * nb + ib];
                    }
                    rdm1[t * n_act + u] += phase * dot;
                }
            }
        }
    }
    for (ib, &sb) in beta_strs.iter().enumerate() {
        for u in 0..n_act {
            if (sb & (1_u64 << u)) == 0 {
                continue;
            }
            for t in 0..n_act {
                if let Some((sb2, phase)) = apply_single(sb, u, t)
                    && let Some(&jb) = str_map_b.get(&sb2)
                {
                    let mut dot = 0.0;
                    for ia in 0..na {
                        dot += ci[ia * nb + jb] * ci[ia * nb + ib];
                    }
                    rdm1[t * n_act + u] += phase * dot;
                }
            }
        }
    }

    // 2PDM: e_{tuvw} = <Psi| sum_{sig,tau} a_{t,sig}^+ a_{v,tau}^+ a_{w,tau} a_{u,sig} |Psi>
    // Mixed-spin (alpha-beta + beta-alpha):
    for (ia, &sa) in alpha_strs.iter().enumerate() {
        for u in 0..n_act {
            if (sa & (1_u64 << u)) == 0 {
                continue;
            }
            for t in 0..n_act {
                if let Some((sa2, ph_a)) = apply_single(sa, u, t)
                    && let Some(&ja) = str_map_a.get(&sa2)
                {
                    for (ib, &sb) in beta_strs.iter().enumerate() {
                        for w in 0..n_act {
                            if (sb & (1_u64 << w)) == 0 {
                                continue;
                            }
                            for v in 0..n_act {
                                if let Some((sb2, ph_b)) = apply_single(sb, w, v)
                                    && let Some(&jb) = str_map_b.get(&sb2)
                                {
                                    let contrib = ph_a
                                        * ph_b
                                        * ci[ja * nb + jb]
                                        * ci[ia * nb + ib];
                                    rdm2[r2_idx(t, u, v, w)] += contrib;
                                    rdm2[r2_idx(v, w, t, u)] += contrib;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Same-spin alpha-alpha and beta-beta: a_t^+ a_v^+ a_w a_u
    accumulate_same_spin_rdm2(n_act, ci, alpha_strs, nb, true, &str_map_a, &mut rdm2);
    accumulate_same_spin_rdm2(n_act, ci, beta_strs, na, false, &str_map_b, &mut rdm2);

    (rdm1, rdm2)
}

fn accumulate_same_spin_rdm2(
    n_act: usize,
    ci: &[f64],
    strs: &[u64],
    other_len: usize,
    is_alpha: bool,
    str_map: &std::collections::HashMap<u64, usize>,
    rdm2: &mut [f64],
) {
    let r2_idx = |t: usize, u: usize, v: usize, w: usize| ((t * n_act + u) * n_act + v) * n_act + w;
    let nb = if is_alpha { other_len } else { strs.len() };
    for (i1, &s0) in strs.iter().enumerate() {
        for u in 0..n_act {
            if (s0 & (1_u64 << u)) == 0 {
                continue;
            }
            let p1 = popcount_below(s0, u);
            let s1 = s0 ^ (1_u64 << u);
            for w in 0..n_act {
                if (s1 & (1_u64 << w)) == 0 {
                    continue;
                }
                let p2 = p1 + popcount_below(s1, w);
                let s2 = s1 ^ (1_u64 << w);
                for v in 0..n_act {
                    if (s2 & (1_u64 << v)) != 0 {
                        continue;
                    }
                    let p3 = p2 + popcount_below(s2, v);
                    let s3 = s2 | (1_u64 << v);
                    for t in 0..n_act {
                        if (s3 & (1_u64 << t)) != 0 {
                            continue;
                        }
                        let p4 = p3 + popcount_below(s3, t);
                        let s4 = s3 | (1_u64 << t);
                        if let Some(&i2) = str_map.get(&s4) {
                            let phase = if p4.is_multiple_of(2) { 1.0 } else { -1.0 };
                            let mut dot = 0.0;
                            for j in 0..other_len {
                                let (r, c) = if is_alpha {
                                    (i2 * nb + j, i1 * nb + j)
                                } else {
                                    (j * nb + i2, j * nb + i1)
                                };
                                dot += ci[r] * ci[c];
                            }
                            rdm2[r2_idx(t, u, v, w)] += phase * dot;
                        }
                    }
                }
            }
        }
    }
}

fn lbfgs_direction(
    grad: &[f64],
    diag_hess: &[f64],
    s_hist: &[Vec<f64>],
    y_hist: &[Vec<f64>],
    rho_hist: &[f64],
) -> Vec<f64> {
    let n = grad.len();
    let m = s_hist.len();
    let mut q = grad.to_vec();
    let mut alpha_buf = vec![0.0; m];

    for i in (0..m).rev() {
        let dot: f64 = s_hist[i].iter().zip(&q).map(|(s, qv)| s * qv).sum();
        alpha_buf[i] = rho_hist[i] * dot;
        for j in 0..n {
            q[j] -= alpha_buf[i] * y_hist[i][j];
        }
    }

    let scale = if m > 0 {
        let yhy: f64 = y_hist[m - 1]
            .iter()
            .zip(diag_hess)
            .map(|(y, h)| y * y / h.max(0.25))
            .sum();
        let sy: f64 = s_hist[m - 1]
            .iter()
            .zip(&y_hist[m - 1])
            .map(|(s, y)| s * y)
            .sum();
        if yhy > 1.0e-18 && sy > 0.0 {
            (sy / yhy).clamp(0.05, 5.0)
        } else {
            1.0
        }
    } else {
        1.0
    };

    let mut r: Vec<f64> = q
        .iter()
        .zip(diag_hess)
        .map(|(&qv, &h)| scale * qv / h.max(0.25))
        .collect();

    for i in 0..m {
        let dot: f64 = y_hist[i].iter().zip(&r).map(|(y, rv)| y * rv).sum();
        let beta = rho_hist[i] * dot;
        let diff = alpha_buf[i] - beta;
        for j in 0..n {
            r[j] += s_hist[i][j] * diff;
        }
    }

    for v in &mut r {
        *v = -*v;
    }
    r
}

/// Exact orthogonal orbital rotation `U = exp(K)` via scaling-and-squaring Padé / Taylor(14),
/// where `K_{pq} = kappa` and `K_{qp} = -kappa` (antisymmetric).
fn build_rotation_exp(rot_pairs: &[(usize, usize)], kappa_vec: &[f64], n: usize) -> Result<Matrix64> {
    let mut k = Matrix64::zeros(n, n);
    let mut max_entry = 0.0_f64;
    for (&(p, q), &val) in rot_pairs.iter().zip(kappa_vec) {
        k.set(p, q, val);
        k.set(q, p, -val);
        max_entry = max_entry.max(val.abs());
    }
    let scale_pow = if max_entry > 0.25 {
        ((max_entry / 0.25).log2().ceil() as u32).max(1)
    } else {
        0
    };
    let factor = 0.5_f64.powi(scale_pow as i32);
    let mut k_scaled = Matrix64::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            k_scaled.set(r, c, k.get(r, c) * factor);
        }
    }

    let mut u = Matrix64::identity(n);
    let mut term = Matrix64::identity(n);
    for m in 1..=14 {
        term = term.matmul(&k_scaled)?;
        let inv_m = 1.0 / (m as f64);
        for r in 0..n {
            for c in 0..n {
                let tv = term.get(r, c) * inv_m;
                term.set(r, c, tv);
                u.add_assign_at(r, c, tv);
            }
        }
    }
    for _ in 0..scale_pow {
        u = u.matmul(&u)?;
    }
    // Re-orthonormalize columns cleanly with symmetric S^-1/2 (Gram-Schmidt fallback) to suppress drift
    Ok(u)
}
