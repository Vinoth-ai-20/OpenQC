//! Pure-Rust Density Fitting / Resolution of the Identity (`RI`) Coulomb metric,
//! three-center integrals, and in-core orthogonalized `B^P_{mu,nu}` builder.
//!
//! Uses McMurchie-Davidson recurrences for arbitrary angular momentum ($s, p, d, f, g, h, i, \dots$)
//! and exact real solid spherical harmonic transforms from [`crate::spherical`].
//!
//! Given orbital basis $\{\phi_\mu\}$ and auxiliary basis $\{\chi_P\}$:
//! - Two-center Coulomb metric: $J_{PQ} = (P | Q)$
//! - Metric inverse square root: $J^{-1/2} = U \Lambda^{-1/2} U^T$ (eigenvalues $\le$ cutoff dropped)
//! - Three-center integrals: $I_{\mu\nu,Q} = (\mu\nu | Q)$
//! - Orthogonalized tensor: $B^P_{\mu\nu} = \sum_Q (J^{-1/2})_{PQ} (\mu\nu | Q)$
//!
//! Then:
//! - Coulomb matrix: $J_{\mu\nu}[D] = \sum_P B^P_{\mu\nu} \left(\sum_{\lambda\sigma} B^P_{\lambda\sigma} D_{\lambda\sigma}\right)$
//! - Exchange matrix (from occupied orbitals $C_{\text{occ}}$):
//!   $K_{\mu\nu} = \sum_{P,i} \left(\sum_\lambda B^P_{\mu\lambda} C_{\lambda i}\right)\left(\sum_\sigma B^P_{\nu\sigma} C_{\sigma i}\right)$

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use quantum_types::{EngineError, Result};
use rayon::prelude::*;

use crate::hermite::{HermiteCoulombTable, HermiteRScratch, hermite_e_1d_into};
use crate::spherical::cartesian_to_spherical_matrix;
use crate::two_electron::{SchwarzMatrix, shell_pair_data_for_df};

/// Default eigenvalue cutoff for the Coulomb metric $J_{PQ}$ eigendecomposition.
pub const DEFAULT_DF_METRIC_CUTOFF: f64 = 1.0e-10;

/// Default Schwarz screening threshold for three-center integrals $(\mu\nu|P)$.
pub const DEFAULT_DF_SCHWARZ_TOL: f64 = 1.0e-12;

const TWO_PI_25: f64 = 34.986_836_655_249_726; // 2 * pi^(5/2)

/// Precomputed single-center Hermite expansion data for one auxiliary shell.
struct AuxPrimData {
    p: f64,
    inv_p: f64,
    ex: Vec<f64>,
    ey: Vec<f64>,
    ez: Vec<f64>,
    t_dim: usize,
    norms: Vec<f64>,
}

struct AuxShellData {
    l: usize,
    n_cart: usize,
    n_func: usize,
    center: [f64; 3],
    tuples: Vec<[u8; 3]>,
    sph_mat: Option<Vec<f64>>,
    prims: Vec<AuxPrimData>,
}

impl AuxShellData {
    fn build(shell: &ContractedShell) -> Result<Self> {
        let l = shell.angular_momentum.0 as usize;
        let tuples = cartesian_tuples(shell.angular_momentum.0);
        let n_cart = tuples.len();
        let (n_func, sph_mat) = if shell.is_spherical && shell.angular_momentum.0 >= 2 {
            let (rows, cols, m) = cartesian_to_spherical_matrix(shell.angular_momentum.0)?;
            debug_assert_eq!(cols, n_cart);
            (rows, Some(m))
        } else {
            (n_cart, None)
        };
        let pos = shell.center_bohr.0;
        let mut prims = Vec::with_capacity(shell.primitives.len());
        let mut buf = Vec::new();
        for prim in &shell.primitives {
            let alpha = prim.exponent;
            // Single Gaussian expanded in Hermite Gaussians at its own center:
            // E_t^{lx, 0}(alpha, 0) with PA = PB = 0 and exp(-mu * 0) = 1.
            let (stride_j, stride_t) =
                hermite_e_1d_into(l, 0, alpha, 0.0, pos[0], pos[0], &mut buf);
            debug_assert_eq!(stride_j, 1);
            let mut ex = vec![0.0_f64; (l + 1) * stride_t];
            for i in 0..=l {
                for t in 0..=i {
                    ex[i * stride_t + t] = buf[i * stride_t + t];
                }
            }
            // Isotropy: ey and ez equal ex for a single-center Gaussian!
            let ey = ex.clone();
            let ez = ex.clone();
            let norms: Vec<f64> = tuples
                .iter()
                .map(|&[lx, ly, lz]| prim.coefficient * cartesian_normalization(alpha, lx, ly, lz))
                .collect();
            prims.push(AuxPrimData {
                p: alpha,
                inv_p: 1.0 / alpha,
                ex,
                ey,
                ez,
                t_dim: stride_t,
                norms,
            });
        }
        Ok(Self {
            l,
            n_cart,
            n_func,
            center: pos,
            tuples,
            sph_mat,
            prims,
        })
    }
}

/// Evaluate one two-center auxiliary shell block $(P | Q)$ of shape `(p.n_func, q.n_func)`.
fn eval_2c_block(p: &AuxShellData, q: &AuxShellData, r_scratch: &mut HermiteRScratch) -> Vec<f64> {
    let mut cart = vec![0.0_f64; p.n_cart * q.n_cart];
    let l_tot = p.l + q.l;
    let dx = p.center[0] - q.center[0];
    let dy = p.center[1] - q.center[1];
    let dz = p.center[2] - q.center[2];
    let pc = [dx, dy, dz];

    for pp in &p.prims {
        for pq in &q.prims {
            let sum_pq = pp.p + pq.p;
            let rho = pp.p * pq.p / sum_pq;
            let prefactor = TWO_PI_25 * pp.inv_p * pq.inv_p / sum_pq.sqrt();
            let r_dim = HermiteCoulombTable::compute_into(l_tot, rho, pc, r_scratch);
            let r_data = &r_scratch.r0;

            for (ip, &[px, py, pz]) in p.tuples.iter().enumerate() {
                let (px, py, pz) = (px as usize, py as usize, pz as usize);
                let np = pp.norms[ip];
                for (iq, &[qx, qy, qz]) in q.tuples.iter().enumerate() {
                    let (qx, qy, qz) = (qx as usize, qy as usize, qz as usize);
                    let w_pq = prefactor * np * pq.norms[iq];
                    let mut val = 0.0_f64;
                    for t in 0..=px {
                        let et = pp.ex[px * pp.t_dim + t];
                        if et == 0.0 {
                            continue;
                        }
                        for u in 0..=py {
                            let etu = et * pp.ey[py * pp.t_dim + u];
                            if etu == 0.0 {
                                continue;
                            }
                            for v in 0..=pz {
                                let etuv = etu * pp.ez[pz * pp.t_dim + v];
                                if etuv == 0.0 {
                                    continue;
                                }
                                for tau in 0..=qx {
                                    let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                                    let e_tau = sign_t * pq.ex[qx * pq.t_dim + tau];
                                    if e_tau == 0.0 {
                                        continue;
                                    }
                                    for nu in 0..=qy {
                                        let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                                        let e_nu = e_tau * sign_u * pq.ey[qy * pq.t_dim + nu];
                                        if e_nu == 0.0 {
                                            continue;
                                        }
                                        let r_row = ((t + tau) * r_dim + (u + nu)) * r_dim;
                                        for phi in 0..=qz {
                                            let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                                            let e_phi = e_nu * sign_v * pq.ez[qz * pq.t_dim + phi];
                                            if e_phi == 0.0 {
                                                continue;
                                            }
                                            val += etuv * e_phi * r_data[r_row + v + phi];
                                        }
                                    }
                                }
                            }
                        }
                    }
                    cart[ip * q.n_cart + iq] += w_pq * val;
                }
            }
        }
    }

    // Transform P then Q if spherical
    let t0 = if let Some(ref mp) = p.sph_mat {
        let mut dst = vec![0.0_f64; p.n_func * q.n_cart];
        for o in 0..p.n_func {
            for i in 0..p.n_cart {
                let w = mp[o * p.n_cart + i];
                if w == 0.0 {
                    continue;
                }
                for j in 0..q.n_cart {
                    dst[o * q.n_cart + j] += w * cart[i * q.n_cart + j];
                }
            }
        }
        dst
    } else {
        cart
    };

    if let Some(ref mq) = q.sph_mat {
        let mut dst = vec![0.0_f64; p.n_func * q.n_func];
        for i in 0..p.n_func {
            for o in 0..q.n_func {
                let mut acc = 0.0_f64;
                for j in 0..q.n_cart {
                    let w = mq[o * q.n_cart + j];
                    if w != 0.0 {
                        acc += w * t0[i * q.n_cart + j];
                    }
                }
                dst[i * q.n_func + o] = acc;
            }
        }
        dst
    } else {
        t0
    }
}

/// Compute the symmetric two-center auxiliary Coulomb metric matrix $J_{PQ} = (P | Q)$.
pub fn compute_df_2c_metric(aux_basis: &BasisSet) -> Result<Matrix64> {
    let aux_data: Result<Vec<AuxShellData>> =
        aux_basis.shells.iter().map(AuxShellData::build).collect();
    let aux_data = aux_data?;
    let ns = aux_data.len();
    let n_aux = aux_basis.n_basis();

    let pairs: Vec<(usize, usize)> = (0..ns).flat_map(|i| (0..=i).map(move |j| (i, j))).collect();

    let blocks: Vec<(usize, usize, Vec<f64>)> = pairs
        .into_par_iter()
        .map_init(HermiteRScratch::default, |r_scratch, (ip, iq)| {
            let blk = eval_2c_block(&aux_data[ip], &aux_data[iq], r_scratch);
            (ip, iq, blk)
        })
        .collect();

    let mut j = Matrix64::zeros(n_aux, n_aux);
    for (ip, iq, blk) in blocks {
        let off_p = aux_basis.shell_ao_offsets[ip];
        let off_q = aux_basis.shell_ao_offsets[iq];
        let np = aux_data[ip].n_func;
        let nq = aux_data[iq].n_func;
        for a in 0..np {
            for b in 0..nq {
                let v = blk[a * nq + b];
                j.set(off_p + a, off_q + b, v);
                j.set(off_q + b, off_p + a, v);
            }
        }
    }
    Ok(j)
}

/// Compute the symmetric inverse square root $J^{-1/2}$ using eigendecomposition with cutoff `cutoff`.
/// Returns `(j_inv_sqrt, n_kept, min_kept_eig)`.
pub fn metric_inv_sqrt(j_metric: &Matrix64, cutoff: f64) -> Result<(Matrix64, usize, f64)> {
    let n = j_metric.nrows();
    if n == 0 || j_metric.ncols() != n {
        return Err(EngineError::InvalidBasisSet {
            basis: "aux".into(),
            reason: "empty or non-square DF metric matrix".into(),
        });
    }
    let eig = j_metric.symmetric_eigh()?;
    let mut kept = 0usize;
    let mut min_kept = f64::INFINITY;
    let mut scaled = Matrix64::zeros(n, n);
    for (col, &lam) in eig.eigenvalues.iter().enumerate() {
        if lam.is_finite() && lam > cutoff {
            kept += 1;
            min_kept = min_kept.min(lam);
            let inv_s = 1.0 / lam.sqrt();
            for row in 0..n {
                scaled.set(row, col, eig.eigenvectors.get(row, col) * inv_s);
            }
        }
    }
    if kept == 0 {
        return Err(EngineError::InvalidBasisSet {
            basis: "aux".into(),
            reason: "DF metric has no eigenvalues above cutoff".into(),
        });
    }
    // J^{-1/2} = U * Lambda^{-1/2} * U^T, stored as (n_aux, n_aux)
    let j_inv_sqrt = scaled.matmul(&eig.eigenvectors.transpose())?;
    Ok((j_inv_sqrt, kept, min_kept))
}

/// In-core orthogonalized three-center density-fitting tensor $B^P_{\mu\nu}$
/// stored packed over the lower triangle `mu >= nu` (`n_pairs = n_basis * (n_basis + 1) / 2`).
#[derive(Debug, Clone)]
pub struct DfIntegrals {
    pub n_basis: usize,
    pub n_aux: usize,
    pub n_aux_kept: usize,
    pub min_kept_eig: f64,
    pub n_pairs: usize,
    pub n_screened_shell_pairs: usize,
    pub n_total_shell_pairs: usize,
    /// Flat row-major array of shape `(n_aux, n_pairs)`: `b[p * n_pairs + pair_idx(mu, nu)]`.
    b: Vec<f64>,
}

#[inline]
pub fn packed_pair_index(mu: usize, nu: usize) -> usize {
    if mu >= nu {
        mu * (mu + 1) / 2 + nu
    } else {
        nu * (nu + 1) / 2 + mu
    }
}

impl DfIntegrals {
    /// Build `DfIntegrals` for `(orb_basis, aux_basis)` with Schwarz screening and metric cutoff.
    pub fn build(
        orb_basis: &BasisSet,
        aux_basis: &BasisSet,
        schwarz_tol: f64,
        metric_cutoff: f64,
        budget_bytes: Option<u64>,
    ) -> Result<Self> {
        let n_basis = orb_basis.n_basis();
        let n_aux = aux_basis.n_basis();
        let n_pairs = n_basis * (n_basis + 1) / 2;
        let est_bytes = (n_aux as u128) * (n_pairs as u128) * 8;
        if let Some(budget) = budget_bytes
            && est_bytes > u128::from(budget)
        {
            return Err(EngineError::UnsupportedFeature(format!(
                "in-core DF tensor requires {:.1} MiB > budget {:.1} MiB",
                (est_bytes as f64) / (1024.0 * 1024.0),
                (budget as f64) / (1024.0 * 1024.0)
            )));
        }

        let j_metric = compute_df_2c_metric(aux_basis)?;
        let (j_inv_sqrt, n_aux_kept, min_kept_eig) = metric_inv_sqrt(&j_metric, metric_cutoff)?;
        let max_q_aux = (0..n_aux)
            .map(|i| j_metric.get(i, i).max(0.0).sqrt())
            .fold(0.0_f64, f64::max);

        let schwarz = SchwarzMatrix::compute(orb_basis)?;
        let aux_data: Result<Vec<AuxShellData>> =
            aux_basis.shells.iter().map(AuxShellData::build).collect();
        let aux_data = aux_data?;

        let n_orb_shells = orb_basis.shells.len();
        let mut active_pairs = Vec::new();
        let mut total_pairs = 0usize;
        let mut screened_pairs = 0usize;
        for si in 0..n_orb_shells {
            for sj in 0..=si {
                total_pairs += 1;
                if schwarz.get(si, sj) * max_q_aux < schwarz_tol {
                    screened_pairs += 1;
                } else {
                    active_pairs.push((si, sj));
                }
            }
        }

        // Compute raw 3-center tensor I[pair, q] in parallel over active orbital shell pairs,
        // then multiply by J^{-1/2} on the aux index to produce B[p, pair].
        let mut i3c = vec![0.0_f64; n_aux * n_pairs];

        // Parallelize over auxiliary shells so each thread writes disjoint rows of i3c!
        let aux_offsets = &aux_basis.shell_ao_offsets;
        let aux_slices: Vec<(usize, usize, Vec<f64>)> = (0..aux_data.len())
            .into_par_iter()
            .map_init(
                || {
                    (
                        HermiteRScratch::default(),
                        Vec::<f64>::new(),
                        Vec::<f64>::new(),
                    )
                },
                |(r_scratch, cart_buf, p_terms), ip| {
                    let ad = &aux_data[ip];
                    let n_p = ad.n_func;
                    let off_p = aux_offsets[ip];
                    let mut rows = vec![0.0_f64; n_p * n_pairs];
                    for &(si, sj) in &active_pairs {
                        let sa = &orb_basis.shells[si];
                        let sb = &orb_basis.shells[sj];
                        let off_a = orb_basis.shell_ao_offsets[si];
                        let off_b = orb_basis.shell_ao_offsets[sj];
                        let na = sa.n_functions();
                        let nb = sb.n_functions();
                        let pair_ab = shell_pair_data_for_df(sa, sb);
                        eval_3c_shell_block_into(
                            &pair_ab, sa, sb, ad, r_scratch, cart_buf, p_terms,
                        );
                        // cart_buf now holds (na, nb, n_p) row-major
                        for a in 0..na {
                            let mu = off_a + a;
                            let b_end = if si == sj { a + 1 } else { nb };
                            for b in 0..b_end {
                                let nu = off_b + b;
                                let pidx = packed_pair_index(mu, nu);
                                let base = (a * nb + b) * n_p;
                                for k in 0..n_p {
                                    rows[k * n_pairs + pidx] = cart_buf[base + k];
                                }
                            }
                        }
                    }
                    (off_p, n_p, rows)
                },
            )
            .collect();

        for (off_p, n_p, rows) in aux_slices {
            i3c[off_p * n_pairs..(off_p + n_p) * n_pairs].copy_from_slice(&rows);
        }

        // B = J^{-1/2} * I  -> (n_aux, n_aux) * (n_aux, n_pairs)
        let mut b = vec![0.0_f64; n_aux * n_pairs];
        let j_ref = &j_inv_sqrt;
        let j_data: Vec<f64> = (0..n_aux)
            .flat_map(|r| (0..n_aux).map(move |c| j_ref.get(r, c)))
            .collect();
        b.par_chunks_mut(n_pairs)
            .enumerate()
            .for_each(|(p, b_row)| {
                let j_row = &j_data[p * n_aux..(p + 1) * n_aux];
                for q in 0..n_aux {
                    let w = j_row[q];
                    if w.abs() < 1.0e-18 {
                        continue;
                    }
                    let i_row = &i3c[q * n_pairs..(q + 1) * n_pairs];
                    for (dst, &src) in b_row.iter_mut().zip(i_row.iter()) {
                        *dst += w * src;
                    }
                }
            });

        Ok(Self {
            n_basis,
            n_aux,
            n_aux_kept,
            min_kept_eig,
            n_pairs,
            n_screened_shell_pairs: screened_pairs,
            n_total_shell_pairs: total_pairs,
            b,
        })
    }

    /// Reconstruct one approximate four-center ERI $(\mu\nu|\lambda\sigma)_{\text{RI}} = \sum_P B^P_{\mu\nu} B^P_{\lambda\sigma}$.
    #[must_use]
    pub fn approx_eri(&self, mu: usize, nu: usize, lam: usize, sig: usize) -> f64 {
        let p1 = packed_pair_index(mu, nu);
        let p2 = packed_pair_index(lam, sig);
        let mut sum = 0.0_f64;
        for k in 0..self.n_aux {
            sum += self.b[k * self.n_pairs + p1] * self.b[k * self.n_pairs + p2];
        }
        sum
    }

    /// Compute the density-fitted Coulomb matrix $J_{\mu\nu}[D]$ for symmetric density `density`.
    #[must_use]
    pub fn compute_j(&self, density: &Matrix64) -> Matrix64 {
        let n = self.n_basis;
        let mut d_packed = vec![0.0_f64; self.n_pairs];
        for mu in 0..n {
            for nu in 0..mu {
                let idx = mu * (mu + 1) / 2 + nu;
                d_packed[idx] = 2.0 * density.get(mu, nu);
            }
            d_packed[mu * (mu + 1) / 2 + mu] = density.get(mu, mu);
        }

        let v: Vec<f64> = (0..self.n_aux)
            .into_par_iter()
            .map(|k| {
                let row = &self.b[k * self.n_pairs..(k + 1) * self.n_pairs];
                let mut acc = 0.0_f64;
                for (&bv, &dv) in row.iter().zip(d_packed.iter()) {
                    acc += bv * dv;
                }
                acc
            })
            .collect();

        let j_packed: Vec<f64> = (0..self.n_pairs)
            .into_par_iter()
            .map(|pidx| {
                let mut acc = 0.0_f64;
                for k in 0..self.n_aux {
                    acc += self.b[k * self.n_pairs + pidx] * v[k];
                }
                acc
            })
            .collect();

        let mut j = Matrix64::zeros(n, n);
        for mu in 0..n {
            for nu in 0..=mu {
                let val = j_packed[mu * (mu + 1) / 2 + nu];
                j.set(mu, nu, val);
                j.set(nu, mu, val);
            }
        }
        j
    }

    /// Compute the density-fitted exchange matrix $K_{\mu\nu} = \sum_{P,i} M^P_{\mu i} M^P_{\nu i}$
    /// from occupied MO coefficients `c_occ` (`n_basis x n_occ`), corresponding to $D = C_{\text{occ}} C_{\text{occ}}^T$.
    #[must_use]
    pub fn compute_k_from_occ(&self, c_occ: &Matrix64) -> Matrix64 {
        let n = self.n_basis;
        let n_occ = c_occ.ncols();
        if n_occ == 0 {
            return Matrix64::zeros(n, n);
        }
        let c_data: Vec<f64> = (0..n)
            .flat_map(|r| (0..n_occ).map(move |c| c_occ.get(r, c)))
            .collect();
        let k_data = (0..self.n_aux)
            .into_par_iter()
            .fold(
                || (vec![0.0_f64; n * n], vec![0.0_f64; n * n_occ]),
                |(mut k_acc, mut m_buf), k| {
                    let b_row = &self.b[k * self.n_pairs..(k + 1) * self.n_pairs];
                    m_buf.fill(0.0);
                    for mu in 0..n {
                        let base_tri = mu * (mu + 1) / 2;
                        for nu in 0..=mu {
                            let bv = b_row[base_tri + nu];
                            if bv == 0.0 {
                                continue;
                            }
                            let m_mu = mu * n_occ;
                            let c_nu = nu * n_occ;
                            for i in 0..n_occ {
                                m_buf[m_mu + i] += bv * c_data[c_nu + i];
                            }
                            if nu != mu {
                                let m_nu = nu * n_occ;
                                let c_mu = mu * n_occ;
                                for i in 0..n_occ {
                                    m_buf[m_nu + i] += bv * c_data[c_mu + i];
                                }
                            }
                        }
                    }
                    // K += M * M^T (upper/lower symmetric accumulation)
                    for mu in 0..n {
                        let m_mu = &m_buf[mu * n_occ..(mu + 1) * n_occ];
                        for nu in 0..=mu {
                            let m_nu = &m_buf[nu * n_occ..(nu + 1) * n_occ];
                            let mut dot = 0.0_f64;
                            for i in 0..n_occ {
                                dot += m_mu[i] * m_nu[i];
                            }
                            k_acc[mu * n + nu] += dot;
                        }
                    }
                    (k_acc, m_buf)
                },
            )
            .map(|(k_acc, _)| k_acc)
            .reduce(
                || vec![0.0_f64; n * n],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b.iter()) {
                        *x += *y;
                    }
                    a
                },
            );

        let mut k_mat = Matrix64::zeros(n, n);
        for mu in 0..n {
            for nu in 0..=mu {
                let v = k_data[mu * n + nu];
                k_mat.set(mu, nu, v);
                k_mat.set(nu, mu, v);
            }
        }
        k_mat
    }

    /// Transform `B^P_{mu,nu}` into the occupied-virtual block `B^P_{ia}` of shape `(n_occ * n_virt, n_aux)`.
    #[must_use]
    pub fn transform_to_ov(&self, c_occ: &Matrix64, c_virt: &Matrix64) -> Vec<f64> {
        let n = self.n_basis;
        let n_occ = c_occ.ncols();
        let n_virt = c_virt.ncols();
        let n_aux = self.n_aux;
        let c_o: Vec<f64> = (0..n)
            .flat_map(|r| (0..n_occ).map(move |c| c_occ.get(r, c)))
            .collect();
        let c_v: Vec<f64> = (0..n)
            .flat_map(|r| (0..n_virt).map(move |c| c_virt.get(r, c)))
            .collect();

        // Compute per-auxiliary-function matrix (n_occ, n_virt), then transpose into (n_occ * n_virt, n_aux)
        let per_p: Vec<Vec<f64>> = (0..n_aux)
            .into_par_iter()
            .map(|p| {
                let b_row = &self.b[p * self.n_pairs..(p + 1) * self.n_pairs];
                // Step 1: half[mu, i] = sum_nu B[p, mu, nu] C_occ[nu, i]
                let mut half = vec![0.0_f64; n * n_occ];
                for mu in 0..n {
                    let base_tri = mu * (mu + 1) / 2;
                    for nu in 0..=mu {
                        let bv = b_row[base_tri + nu];
                        if bv == 0.0 {
                            continue;
                        }
                        for i in 0..n_occ {
                            half[mu * n_occ + i] += bv * c_o[nu * n_occ + i];
                        }
                        if nu != mu {
                            for i in 0..n_occ {
                                half[nu * n_occ + i] += bv * c_o[mu * n_occ + i];
                            }
                        }
                    }
                }
                // Step 2: ov[i, a] = sum_mu half[mu, i] C_virt[mu, a]
                let mut ov = vec![0.0_f64; n_occ * n_virt];
                for i in 0..n_occ {
                    for mu in 0..n {
                        let h = half[mu * n_occ + i];
                        if h == 0.0 {
                            continue;
                        }
                        let cv_row = &c_v[mu * n_virt..(mu + 1) * n_virt];
                        let out_row = &mut ov[i * n_virt..(i + 1) * n_virt];
                        for a in 0..n_virt {
                            out_row[a] += h * cv_row[a];
                        }
                    }
                }
                ov
            })
            .collect();

        let mut b_ia = vec![0.0_f64; n_occ * n_virt * n_aux];
        for (p, ov) in per_p.iter().enumerate() {
            for ia in 0..(n_occ * n_virt) {
                b_ia[ia * n_aux + p] = ov[ia];
            }
        }
        b_ia
    }
}

/// Evaluate one three-center shell block `(sa sb | sp)` into `out_buf` of shape `(na, nb, np)`.
fn eval_3c_shell_block_into(
    pair_ab: &crate::two_electron::DfShellPair,
    sa: &ContractedShell,
    sb: &ContractedShell,
    sp: &AuxShellData,
    r_scratch: &mut HermiteRScratch,
    out_buf: &mut Vec<f64>,
    p_terms: &mut Vec<f64>,
) {
    let nca = pair_ab.nca;
    let ncb = pair_ab.ncb;
    let ncp = sp.n_cart;
    let l_ab = pair_ab.la + pair_ab.lb;
    let l_tot = l_ab + sp.l;
    let dim_ab = l_ab + 1;
    let ab_herm_len = dim_ab * dim_ab * dim_ab;
    let p_terms_len = ncp * ab_herm_len;

    let mut cart = vec![0.0_f64; nca * ncb * ncp];
    let jab = pair_ab.j_dim;
    let tab = pair_ab.t_dim;

    for ab in &pair_ab.prims {
        for pp in &sp.prims {
            let sum_pq = ab.p + pp.p;
            let prefactor = TWO_PI_25 * ab.inv_p * pp.inv_p / sum_pq.sqrt();
            let rho = ab.p * pp.p / sum_pq;
            let pc = [
                ab.px - sp.center[0],
                ab.py - sp.center[1],
                ab.pz - sp.center[2],
            ];
            let r_dim = HermiteCoulombTable::compute_into(l_tot, rho, pc, r_scratch);
            let r_data = &r_scratch.r0;

            p_terms.clear();
            p_terms.resize(p_terms_len, 0.0);
            for (ip, &[px, py, pz]) in sp.tuples.iter().enumerate() {
                let (px, py, pz) = (px as usize, py as usize, pz as usize);
                let wp = prefactor * pp.norms[ip];
                let base_p = ip * ab_herm_len;
                for tau in 0..=px {
                    let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                    let e_tau = sign_t * pp.ex[px * pp.t_dim + tau];
                    if e_tau == 0.0 {
                        continue;
                    }
                    for nu in 0..=py {
                        let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                        let e_nu = e_tau * sign_u * pp.ey[py * pp.t_dim + nu];
                        if e_nu == 0.0 {
                            continue;
                        }
                        for phi in 0..=pz {
                            let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                            let w_h = wp * e_nu * sign_v * pp.ez[pz * pp.t_dim + phi];
                            if w_h.abs() < 1.0e-22 {
                                continue;
                            }
                            for t in 0..=l_ab {
                                for u in 0..=(l_ab - t) {
                                    let r_off = ((t + tau) * r_dim + (u + nu)) * r_dim + phi;
                                    let c_off = base_p + (t * dim_ab + u) * dim_ab;
                                    for v in 0..=(l_ab - t - u) {
                                        p_terms[c_off + v] += w_h * r_data[r_off + v];
                                    }
                                }
                            }
                        }
                    }
                }
            }

            for (ia, &[ax, ay, az]) in pair_ab.tuples_a.iter().enumerate() {
                let (ax, ay, az) = (ax as usize, ay as usize, az as usize);
                for (ib, &[bx, by, bz]) in pair_ab.tuples_b.iter().enumerate() {
                    let (bx, by, bz) = (bx as usize, by as usize, bz as usize);
                    let wab_norm = ab.norms[ia * ncb + ib];
                    let ab_stride = (ia * ncb + ib) * ncp;
                    for t in 0..=(ax + bx) {
                        let et = wab_norm * ab.ex[(ax * jab + bx) * tab + t];
                        if et.abs() < 1.0e-22 {
                            continue;
                        }
                        for u in 0..=(ay + by) {
                            let etu = et * ab.ey[(ay * jab + by) * tab + u];
                            if etu.abs() < 1.0e-22 {
                                continue;
                            }
                            for v in 0..=(az + bz) {
                                let etuv = etu * ab.ez[(az * jab + bz) * tab + v];
                                if etuv.abs() < 1.0e-20 {
                                    continue;
                                }
                                let tuv_off = (t * dim_ab + u) * dim_ab + v;
                                for ip in 0..ncp {
                                    cart[ab_stride + ip] +=
                                        etuv * p_terms[ip * ab_herm_len + tuv_off];
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Spherical transforms along A, B, P
    let mut cur = cart;
    let mut na = nca;
    let nb = ncb;
    let mut n_p = ncp;
    if sa.is_spherical
        && sa.angular_momentum.0 >= 2
        && let Ok((rows, _, m)) = cartesian_to_spherical_matrix(sa.angular_momentum.0)
    {
        let rest = nb * n_p;
        let mut dst = vec![0.0_f64; rows * rest];
        for o in 0..rows {
            for i in 0..na {
                let w = m[o * na + i];
                if w == 0.0 {
                    continue;
                }
                let src_s = &cur[i * rest..(i + 1) * rest];
                let dst_s = &mut dst[o * rest..(o + 1) * rest];
                for r in 0..rest {
                    dst_s[r] += w * src_s[r];
                }
            }
        }
        cur = dst;
        na = rows;
    }
    let mut nb_cur = nb;
    if sb.is_spherical
        && sb.angular_momentum.0 >= 2
        && let Ok((rows, _, m)) = cartesian_to_spherical_matrix(sb.angular_momentum.0)
    {
        let mut dst = vec![0.0_f64; na * rows * n_p];
        for a in 0..na {
            for o in 0..rows {
                for i in 0..nb_cur {
                    let w = m[o * nb_cur + i];
                    if w == 0.0 {
                        continue;
                    }
                    let src_s = &cur[(a * nb_cur + i) * n_p..(a * nb_cur + i + 1) * n_p];
                    let dst_s = &mut dst[(a * rows + o) * n_p..(a * rows + o + 1) * n_p];
                    for r in 0..n_p {
                        dst_s[r] += w * src_s[r];
                    }
                }
            }
        }
        cur = dst;
        nb_cur = rows;
    }
    if let Some(ref m) = sp.sph_mat {
        let rows = sp.n_func;
        let outer = na * nb_cur;
        let mut dst = vec![0.0_f64; outer * rows];
        for ab in 0..outer {
            let src_s = &cur[ab * n_p..(ab + 1) * n_p];
            let dst_s = &mut dst[ab * rows..(ab + 1) * rows];
            for o in 0..rows {
                let mut acc = 0.0_f64;
                for i in 0..n_p {
                    acc += m[o * n_p + i] * src_s[i];
                }
                dst_s[o] = acc;
            }
        }
        cur = dst;
        n_p = rows;
    }
    let _ = n_p;
    out_buf.clear();
    out_buf.extend_from_slice(&cur);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::two_electron::compute_eri_tensor;
    use basis_sets::{BasisConvention, load_builtin_aux_basis, load_builtin_basis};
    use molecule_model::{Atom, Molecule};
    use quantum_types::{Charge, Element, SpinMultiplicity};

    fn water() -> Molecule {
        let o = Element::from_symbol("O").unwrap();
        let h = Element::from_symbol("H").unwrap();
        Molecule::new(
            "H2O",
            vec![
                Atom::from_angstrom(o, [0.0, 0.0, 0.1173]),
                Atom::from_angstrom(h, [0.0, 0.7572, -0.4692]),
                Atom::from_angstrom(h, [0.0, -0.7572, -0.4692]),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap()
    }

    #[test]
    fn df_2c_metric_is_symmetric_and_positive_definite() {
        let mol = water();
        let aux = load_builtin_aux_basis("def2-universal-JKFIT", &mol, None).unwrap();
        let j = compute_df_2c_metric(&aux).unwrap();
        let n = aux.n_basis();
        assert_eq!(j.nrows(), n);
        assert_eq!(j.ncols(), n);
        for i in 0..n {
            for k in 0..n {
                assert!((j.get(i, k) - j.get(k, i)).abs() < 1.0e-12);
            }
        }
        let (j_inv_sqrt, kept, min_eig) = metric_inv_sqrt(&j, DEFAULT_DF_METRIC_CUTOFF).unwrap();
        assert_eq!(
            kept, n,
            "expected all eigenvalues > cutoff, min={min_eig:.3e}"
        );
        // Verify J^{-1/2} * J * J^{-1/2} == I
        let id = j_inv_sqrt.matmul(&j).unwrap().matmul(&j_inv_sqrt).unwrap();
        let mut max_err = 0.0_f64;
        for i in 0..n {
            for k in 0..n {
                let target = if i == k { 1.0 } else { 0.0 };
                max_err = max_err.max((id.get(i, k) - target).abs());
            }
        }
        assert!(max_err < 1.0e-9, "J^-1/2 J J^-1/2 max_err = {max_err:.3e}");
    }

    #[test]
    fn df_approx_eri_matches_exact_with_jkfit_and_jk_match_direct() {
        let mol = water();
        let orb = load_builtin_basis("def2-SVP", &mol, Some(BasisConvention::Spherical)).unwrap();
        let aux = load_builtin_aux_basis("def2-universal-JKFIT", &mol, None).unwrap();
        let df = DfIntegrals::build(
            &orb,
            &aux,
            DEFAULT_DF_SCHWARZ_TOL,
            DEFAULT_DF_METRIC_CUTOFF,
            None,
        )
        .unwrap();

        let n = orb.n_basis();
        let exact = compute_eri_tensor(&orb).unwrap();
        let mut max_eri_err = 0.0_f64;
        let mut sum_sq_err = 0.0_f64;
        for a in 0..n {
            for b in 0..=a {
                for c in 0..n {
                    for d in 0..=c {
                        let ex = exact[((a * n + b) * n + c) * n + d];
                        let ri = df.approx_eri(a, b, c, d);
                        let err = (ri - ex).abs();
                        max_eri_err = max_eri_err.max(err);
                        sum_sq_err += err * err;
                    }
                }
            }
        }
        let rms_err = (sum_sq_err / ((n * (n + 1) / 2).pow(2) as f64)).sqrt();
        println!(
            "H2O def2-SVP / def2-universal-JKFIT: max_eri_err={max_eri_err:.3e}, rms_eri_err={rms_err:.3e}"
        );
        assert!(
            max_eri_err < 1.0e-2 && rms_err < 2.0e-4,
            "RI ERI fit error too large: max={max_eri_err:.3e}, rms={rms_err:.3e}"
        );

        // Verify J[D] and K[C_occ] built via DF match exact ERI contraction within fit error.
        let n_occ = 5;
        let mut c_occ = Matrix64::zeros(n, n_occ);
        for i in 0..n_occ {
            c_occ.set(i, i, 1.0);
        }
        let d_alpha = c_occ.matmul(&c_occ.transpose()).unwrap();
        let j_df = df.compute_j(&d_alpha);
        let k_df = df.compute_k_from_occ(&c_occ);
        let mut max_j = 0.0_f64;
        let mut max_k = 0.0_f64;
        for mu in 0..n {
            for nu in 0..n {
                let mut j_ex = 0.0;
                let mut k_ex = 0.0;
                for lam in 0..n {
                    for sig in 0..n {
                        let dls = d_alpha.get(lam, sig);
                        j_ex += exact[((mu * n + nu) * n + lam) * n + sig] * dls;
                        k_ex += exact[((mu * n + lam) * n + nu) * n + sig] * dls;
                    }
                }
                max_j = max_j.max((j_df.get(mu, nu) - j_ex).abs());
                max_k = max_k.max((k_df.get(mu, nu) - k_ex).abs());
            }
        }
        println!("max |J_df - J_ex| = {max_j:.3e}, max |K_df - K_ex| = {max_k:.3e}");
        assert!(max_j < 1.0e-2, "max |J_df - J_ex| = {max_j:.3e}");
        assert!(max_k < 1.0e-2, "max |K_df - K_ex| = {max_k:.3e}");
    }

    #[test]
    fn df_2c_and_3c_match_4c_eri_with_tiny_dummy_s() {
        use crate::two_electron::shell_quartet_eri;
        use basis_sets::{AngularMomentum, ContractedShell, PrimitiveGaussian};
        use quantum_types::Bohr3;

        let alpha_d = 1.0e-10;
        let n_d = cartesian_normalization(alpha_d, 0, 0, 0);
        let dummy_at = |pos: [f64; 3]| ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3::new(pos[0], pos[1], pos[2]),
            angular_momentum: AngularMomentum(0),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha_d,
                coefficient: 1.0 / n_d,
            }],
            is_spherical: false,
        };

        let mol = water();
        let orb = load_builtin_basis("6-31G(d)", &mol, Some(BasisConvention::Cartesian)).unwrap();
        let aux = load_builtin_aux_basis("def2-universal-JKFIT", &mol, None).unwrap();

        // Check 2-center metric (P|Q) on s, p, d, f, g auxiliary shells (including two centers!)
        let j = compute_df_2c_metric(&aux).unwrap();
        let mut max_2c = 0.0_f64;
        for (ip, sp) in aux.shells.iter().enumerate().step_by(5) {
            let dp = dummy_at(sp.center_bohr.0);
            let off_p = aux.shell_ao_offsets[ip];
            for (iq, sq) in aux.shells.iter().enumerate().step_by(7) {
                let dq = dummy_at(sq.center_bohr.0);
                let off_q = aux.shell_ao_offsets[iq];
                let eri = shell_quartet_eri(sp, &dp, sq, &dq).unwrap();
                let np = sp.n_functions();
                let nq = sq.n_functions();
                for a in 0..np {
                    for b in 0..nq {
                        let diff = (j.get(off_p + a, off_q + b) - eri[a * nq + b]).abs();
                        max_2c = max_2c.max(diff);
                    }
                }
            }
        }
        println!("DF 2c vs dummy-s 4c max_diff = {max_2c:.3e}");
        assert!(max_2c < 1.0e-7, "2c mismatch: {max_2c:.3e}");

        // Check 3-center (ab|p) directly via eval_3c_shell_block_into
        let mut r_sc = HermiteRScratch::default();
        let mut out = Vec::new();
        let mut p_t = Vec::new();
        let mut max_3c = 0.0_f64;
        for sa in orb.shells.iter().step_by(3) {
            for sb in orb.shells.iter().step_by(4) {
                let pair_ab = shell_pair_data_for_df(sa, sb);
                for sp in aux.shells.iter().step_by(6) {
                    let ad = AuxShellData::build(sp).unwrap();
                    eval_3c_shell_block_into(&pair_ab, sa, sb, &ad, &mut r_sc, &mut out, &mut p_t);
                    let dp = dummy_at(sp.center_bohr.0);
                    let eri = shell_quartet_eri(sa, sb, sp, &dp).unwrap();
                    for (x, y) in out.iter().zip(eri.iter()) {
                        max_3c = max_3c.max((x - y).abs());
                    }
                }
            }
        }
        println!("DF 3c vs dummy-s 4c max_diff = {max_3c:.3e}");
        assert!(max_3c < 1.0e-7, "3c mismatch: {max_3c:.3e}");
    }
}
