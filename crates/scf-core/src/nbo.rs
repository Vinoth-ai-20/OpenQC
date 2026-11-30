//! NBO-style Natural Population Analysis (`NPA`), Natural Atomic Orbitals (`NAO`),
//! Wiberg bond-order matrix, and natural Lewis lone-pair / 2-center bond analysis.

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecule_model::Molecule;
use quantum_types::Result;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NpaAtomPopulation {
    pub atom_index: usize,
    pub symbol: String,
    pub nuclear_charge: f64,
    pub total_population: f64,
    pub natural_charge: f64,
    pub core_population: f64,
    pub valence_population: f64,
    pub rydberg_population: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LewisBondRecord {
    pub kind: String, // "LP" or "BD"
    pub atoms: Vec<usize>,
    pub occupancy: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NboAnalysisResult {
    pub atom_populations: Vec<NpaAtomPopulation>,
    pub total_electrons_check: f64,
    pub wiberg_bond_indices: Vec<Vec<f64>>,
    pub lewis_orbitals: Vec<LewisBondRecord>,
}

fn minimal_basis_count(z: u8) -> usize {
    match z {
        0 => 0,
        1..=2 => 1,   // 1s
        3..=10 => 5,  // 1s, 2s, 2p(3)
        11..=18 => 9, // + 3s, 3p(3)
        19..=36 => 18,
        37..=54 => 27,
        _ => 36,
    }
}

fn core_count_for_element(z: u8) -> usize {
    match z {
        0..=2 => 0,
        3..=10 => 1,
        11..=18 => 5,
        19..=36 => 9,
        37..=54 => 18,
        _ => 27,
    }
}

/// Perform Reed-Weinstock-Weinhold NAO / NPA, Wiberg bond order, and 2-center Lewis search.
pub fn compute_nbo_analysis(
    molecule: &Molecule,
    basis: &BasisSet,
    overlap: &Matrix64,
    density_total: &Matrix64,
    density_alpha_beta: Option<(&Matrix64, &Matrix64)>,
) -> Result<NboAnalysisResult> {
    let n = basis.n_basis();
    let n_atoms = molecule.atoms.len();
    let mut atom_ao_indices = vec![Vec::<usize>::new(); n_atoms];
    for (s_idx, sh) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        for k in 0..sh.n_functions() {
            atom_ao_indices[sh.atom_index].push(off + k);
        }
    }

    // 1) Pre-NAO per atom via symmetric orthogonalized intra-atomic P_A S_A eigenproblem
    struct PreNao {
        atom: usize,
        coeff_global: Vec<f64>,
        occ: f64,
        is_nmb: bool,
        is_core: bool,
    }

    let mut pre_naos = Vec::with_capacity(n);
    for (a, ao_idxs) in atom_ao_indices.iter().enumerate() {
        let dim = ao_idxs.len();
        if dim == 0 {
            continue;
        }
        let mut s_a = Matrix64::zeros(dim, dim);
        let mut p_a = Matrix64::zeros(dim, dim);
        for (r, &ao_r) in ao_idxs.iter().enumerate() {
            for (c, &ao_c) in ao_idxs.iter().enumerate() {
                s_a.set(r, c, overlap.get(ao_r, ao_c));
                p_a.set(r, c, density_total.get(ao_r, ao_c));
            }
        }
        let s_eig = s_a.symmetric_eigh()?;
        let mut x_a = Matrix64::zeros(dim, dim);
        for k in 0..dim {
            let lam = s_eig.eigenvalues[k].max(1.0e-10);
            let inv_s = lam.sqrt().recip();
            for r in 0..dim {
                let vr = s_eig.eigenvectors.get(r, k);
                for c in 0..dim {
                    x_a.add_assign_at(r, c, inv_s * vr * s_eig.eigenvectors.get(c, k));
                }
            }
        }
        // S_A^{1/2} P_A S_A^{1/2} = (X_A S_A) P_A (S_A X_A)
        let sx_a = s_a.matmul(&x_a)?;
        let p_orth = sx_a.transpose().matmul(&p_a)?.matmul(&sx_a)?;
        let p_eig = p_orth.symmetric_eigh()?;

        // Sort descending by occupancy
        let z_a = molecule.atoms[a].element.atomic_number;
        let n_eff_core = core_count_for_element(z_a);
        let n_nmb = minimal_basis_count(z_a).min(dim);
        let mut order: Vec<usize> = (0..dim).collect();
        order.sort_by(|&i, &j| {
            p_eig.eigenvalues[j]
                .partial_cmp(&p_eig.eigenvalues[i])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let c_loc = x_a.matmul(&p_eig.eigenvectors)?;
        for (rank, &eig_k) in order.iter().enumerate() {
            let mut v = vec![0.0; n];
            for (r, &ao_r) in ao_idxs.iter().enumerate() {
                v[ao_r] = c_loc.get(r, eig_k);
            }
            let occ = p_eig.eigenvalues[eig_k].max(0.0);
            pre_naos.push(PreNao {
                atom: a,
                coeff_global: v,
                occ,
                is_nmb: rank < n_nmb,
                is_core: rank < n_eff_core,
            });
        }
    }

    // 2) Two-step NMB -> Rydberg occupancy-weighted symmetric orthogonalization (OWSO)
    let n_total_nao = pre_naos.len();
    let nmb_idx: Vec<usize> = (0..n_total_nao).filter(|&i| pre_naos[i].is_nmb).collect();
    let ryd_idx: Vec<usize> = (0..n_total_nao).filter(|&i| !pre_naos[i].is_nmb).collect();

    let build_c_sub = |idxs: &[usize]| -> Matrix64 {
        let mut m = Matrix64::zeros(n, idxs.len());
        for (col, &i) in idxs.iter().enumerate() {
            for (r, &val) in pre_naos[i].coeff_global.iter().enumerate().take(n) {
                m.set(r, col, val);
            }
        }
        m
    };

    let c_nmb_raw = build_c_sub(&nmb_idx);
    let w_nmb: Vec<f64> = nmb_idx.iter().map(|&i| pre_naos[i].occ).collect();
    let c_nmb = owso(&c_nmb_raw, overlap, &w_nmb)?;

    // Build unified NAO coefficient matrix C_nao (`n x n_total_nao`) matching pre_naos order
    let mut c_nao = Matrix64::zeros(n, n_total_nao);
    for (col_sub, &orig_idx) in nmb_idx.iter().enumerate() {
        for r in 0..n {
            c_nao.set(r, orig_idx, c_nmb.get(r, col_sub));
        }
    }

    if !ryd_idx.is_empty() {
        let c_ryd_raw = build_c_sub(&ryd_idx);
        // Project Rydberg space orthogonal to NMB: C_ryd' = (I - C_nmb C_nmb^T S) C_ryd
        let ov_nr = c_nmb.transpose().matmul(overlap)?.matmul(&c_ryd_raw)?;
        let corr = c_nmb.matmul(&ov_nr)?;
        let mut c_ryd_orth = Matrix64::zeros(n, ryd_idx.len());
        for r in 0..n {
            for c in 0..ryd_idx.len() {
                c_ryd_orth.set(r, c, c_ryd_raw.get(r, c) - corr.get(r, c));
            }
        }
        let w_ryd: Vec<f64> = ryd_idx.iter().map(|&i| pre_naos[i].occ).collect();
        let c_ryd = owso(&c_ryd_orth, overlap, &w_ryd)?;
        for (col_sub, &orig_idx) in ryd_idx.iter().enumerate() {
            for r in 0..n {
                c_nao.set(r, orig_idx, c_ryd.get(r, col_sub));
            }
        }
    }

    // 3) Transform density into orthonormal NAO basis: P_NAO = (C_NAO^T S) P (S C_NAO)
    let ct_s = c_nao.transpose().matmul(overlap)?;
    let p_nao = ct_s.matmul(density_total)?.matmul(&ct_s.transpose())?;

    let mut atom_pops: Vec<NpaAtomPopulation> = (0..n_atoms)
        .map(|a| NpaAtomPopulation {
            atom_index: a,
            symbol: molecule.atoms[a].element.symbol.to_string(),
            nuclear_charge: molecule.atoms[a].nuclear_charge,
            total_population: 0.0,
            natural_charge: 0.0,
            core_population: 0.0,
            valence_population: 0.0,
            rydberg_population: 0.0,
        })
        .collect();

    let mut total_electrons_check = 0.0;
    for (i, pnao) in pre_naos.iter().enumerate() {
        let occ = p_nao.get(i, i);
        total_electrons_check += occ;
        let pop = &mut atom_pops[pnao.atom];
        pop.total_population += occ;
        if pnao.is_core {
            pop.core_population += occ;
        } else if pnao.is_nmb {
            pop.valence_population += occ;
        } else {
            pop.rydberg_population += occ;
        }
    }
    for pop in &mut atom_pops {
        pop.natural_charge = pop.nuclear_charge - pop.total_population;
    }

    // 4) Wiberg bond index matrix B_AB
    let mut wiberg = vec![vec![0.0_f64; n_atoms]; n_atoms];
    let p_spin_mats = match density_alpha_beta {
        Some((pa, pb)) => Some((
            ct_s.matmul(pa)?.matmul(&ct_s.transpose())?,
            ct_s.matmul(pb)?.matmul(&ct_s.transpose())?,
        )),
        None => None,
    };
    for (i, nao_i) in pre_naos.iter().enumerate().take(n_total_nao) {
        let ai = nao_i.atom;
        for (j, nao_j) in pre_naos.iter().enumerate().take(n_total_nao) {
            let aj = nao_j.atom;
            if ai == aj {
                continue;
            }
            let val = match &p_spin_mats {
                Some((pa_n, pb_n)) => {
                    2.0 * (pa_n.get(i, j).powi(2) + pb_n.get(i, j).powi(2))
                }
                None => p_nao.get(i, j).powi(2),
            };
            wiberg[ai][aj] += val;
        }
    }

    // 5) Lewis search: high-occupancy 1-center Lone Pairs + 2-center atom-pair BD orbitals
    let mut lewis_orbitals = Vec::new();
    let atom_nao_idxs: Vec<Vec<usize>> = (0..n_atoms)
        .map(|a| {
            (0..n_total_nao)
                .filter(|&i| pre_naos[i].atom == a && !pre_naos[i].is_core)
                .collect()
        })
        .collect();

    // Clone working valence P_NAO block for deflation
    let mut p_work = p_nao.clone();
    // 1-center lone pairs on valence NAOs
    for (a, idxs) in atom_nao_idxs.iter().enumerate() {
        if idxs.is_empty() {
            continue;
        }
        let d = idxs.len();
        let mut p_sub = Matrix64::zeros(d, d);
        for r in 0..d {
            for c in 0..d {
                p_sub.set(r, c, p_work.get(idxs[r], idxs[c]));
            }
        }
        let eig = p_sub.symmetric_eigh()?;
        for k in (0..d).rev() {
            if eig.eigenvalues[k] >= 1.85 {
                lewis_orbitals.push(LewisBondRecord {
                    kind: "LP".to_string(),
                    atoms: vec![a],
                    occupancy: eig.eigenvalues[k],
                });
                // Deflate rank-1 lone pair projector out of p_work
                for r in 0..d {
                    let vr = eig.eigenvectors.get(r, k);
                    for c in 0..d {
                        p_work.add_assign_at(
                            idxs[r],
                            idxs[c],
                            -eig.eigenvalues[k] * vr * eig.eigenvectors.get(c, k),
                        );
                    }
                }
            }
        }
    }

    // 2-center bond search over pairs with Wiberg index > 0.4
    for a in 0..n_atoms {
        for b in (a + 1)..n_atoms {
            if wiberg[a][b] < 0.4 {
                continue;
            }
            let mut pair_idxs = atom_nao_idxs[a].clone();
            pair_idxs.extend_from_slice(&atom_nao_idxs[b]);
            let d = pair_idxs.len();
            if d == 0 {
                continue;
            }
            let mut p_pair = Matrix64::zeros(d, d);
            for r in 0..d {
                for c in 0..d {
                    p_pair.set(r, c, p_work.get(pair_idxs[r], pair_idxs[c]));
                }
            }
            let eig = p_pair.symmetric_eigh()?;
            for k in (0..d).rev() {
                if eig.eigenvalues[k] >= 1.75 {
                    lewis_orbitals.push(LewisBondRecord {
                        kind: "BD".to_string(),
                        atoms: vec![a, b],
                        occupancy: eig.eigenvalues[k],
                    });
                }
            }
        }
    }

    Ok(NboAnalysisResult {
        atom_populations: atom_pops,
        total_electrons_check,
        wiberg_bond_indices: wiberg,
        lewis_orbitals,
    })
}

/// Carlson-Keller / Weinhold occupancy-weighted symmetric orthogonalization:
/// $T = W (W C^T S C W)^{-1/2}$ so $C_{\text{orth}}^T S C_{\text{orth}} = I$.
fn owso(c_raw: &Matrix64, overlap: &Matrix64, occ_weights: &[f64]) -> Result<Matrix64> {
    let m = c_raw.ncols();
    if m == 0 {
        return Ok(c_raw.clone());
    }
    let s_raw = c_raw.transpose().matmul(overlap)?.matmul(c_raw)?;
    let w: Vec<f64> = occ_weights.iter().map(|&occ| occ.max(1.0e-3).sqrt()).collect();
    let mut s_w = Matrix64::zeros(m, m);
    for r in 0..m {
        for c in 0..m {
            s_w.set(r, c, w[r] * s_raw.get(r, c) * w[c]);
        }
    }
    let eig = s_w.symmetric_eigh()?;
    let mut sw_inv_half = Matrix64::zeros(m, m);
    for (k, &lam) in eig.eigenvalues.iter().enumerate() {
        if lam <= 1.0e-12 {
            continue;
        }
        let f = lam.sqrt().recip();
        for r in 0..m {
            let vr = eig.eigenvectors.get(r, k);
            for c in 0..=r {
                let d = f * vr * eig.eigenvectors.get(c, k);
                sw_inv_half.add_assign_at(r, c, d);
                if r != c {
                    sw_inv_half.add_assign_at(c, r, d);
                }
            }
        }
    }
    let mut t_mat = Matrix64::zeros(m, m);
    for (r, &wr) in w.iter().enumerate().take(m) {
        for c in 0..m {
            t_mat.set(r, c, wr * sw_inv_half.get(r, c));
        }
    }
    c_raw.matmul(&t_mat)
}
