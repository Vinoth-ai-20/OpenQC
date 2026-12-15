//! Analytical nuclear derivatives of one-electron ($S$, $T$, $V_{ne}$),
//! nuclear-nuclear repulsion, and two-electron repulsion integrals.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use molecule_model::Molecule;
use quantum_types::Result;
use rayon::prelude::*;

use crate::hermite::{
    HermiteCoulombTable, HermiteE1D, HermiteRScratch, hermite_e_1d, hermite_e_1d_into,
};
use crate::spherical::cartesian_to_spherical_matrix;
use crate::two_electron::SchwarzMatrix;

const TWO_PI_25: f64 = 34.986_836_655_249_725; // 2 * pi^(5/2)

/// Compute exact analytical gradient of nuclear-nuclear repulsion energy $\partial E_{\text{nn}} / \partial \mathbf{R}_A$.
#[must_use]
pub fn nuclear_repulsion_gradient(molecule: &Molecule) -> Vec<[f64; 3]> {
    let n = molecule.atoms.len();
    let mut grad = vec![[0.0; 3]; n];
    for i in 0..n {
        let zi = molecule.atoms[i].nuclear_charge;
        let ri = molecule.atoms[i].position_bohr.0;
        for j in (i + 1)..n {
            let zj = molecule.atoms[j].nuclear_charge;
            let rj = molecule.atoms[j].position_bohr.0;
            let dx = ri[0] - rj[0];
            let dy = ri[1] - rj[1];
            let dz = ri[2] - rj[2];
            let r2 = dx * dx + dy * dy + dz * dz;
            let inv_r3 = 1.0 / (r2 * r2.sqrt());
            let factor = -zi * zj * inv_r3;
            let gx = factor * dx;
            let gy = factor * dy;
            let gz = factor * dz;
            grad[i][0] += gx;
            grad[i][1] += gy;
            grad[i][2] += gz;
            grad[j][0] -= gx;
            grad[j][1] -= gy;
            grad[j][2] -= gz;
        }
    }
    grad
}

/// Contract analytical one-electron integral derivatives with density matrix $P$ and
/// energy-weighted density matrix $W$:
/// $$\sum_{\mu\nu} \left[ P_{\mu\nu} \frac{\partial (T_{\mu\nu} + V^{\text{ne}}_{\mu\nu})}{\partial \mathbf{R}_A} - W_{\mu\nu} \frac{\partial S_{\mu\nu}}{\partial \mathbf{R}_A} \right]$$
pub fn one_electron_gradient_contraction(
    molecule: &Molecule,
    basis: &BasisSet,
    density_p: &Matrix64,
    energy_weighted_w: &Matrix64,
) -> Result<Vec<[f64; 3]>> {
    let n_atoms = molecule.atoms.len();
    let n_shells = basis.shells.len();
    let mut grad = vec![[0.0; 3]; n_atoms];

    for i in 0..n_shells {
        let sa = &basis.shells[i];
        let off_a = basis.shell_ao_offsets[i];
        let na = sa.n_functions();
        for j in 0..=i {
            let sb = &basis.shells[j];
            let off_b = basis.shell_ao_offsets[j];
            let nb = sb.n_functions();
            let pair_deg = if i == j { 1.0 } else { 2.0 };

            let mut p_ao = vec![0.0; na * nb];
            let mut w_ao = vec![0.0; na * nb];
            for a in 0..na {
                for b in 0..nb {
                    p_ao[a * nb + b] = pair_deg * density_p.get(off_a + a, off_b + b);
                    w_ao[a * nb + b] = pair_deg * energy_weighted_w.get(off_a + a, off_b + b);
                }
            }

            let p_cart = backtransform_pair_to_cart(sa, sb, &p_ao)?;
            let w_cart = backtransform_pair_to_cart(sa, sb, &w_ao)?;

            accumulate_shell_pair_1e_grad(molecule, sa, sb, &p_cart, &w_cart, &mut grad);
        }
    }

    if !basis.ecps.is_empty() {
        let g_ecp = crate::ecp::ecp_gradient_contraction(n_atoms, basis, density_p)?;
        for a in 0..n_atoms {
            grad[a][0] += g_ecp[a][0];
            grad[a][1] += g_ecp[a][1];
            grad[a][2] += g_ecp[a][2];
        }
    }

    Ok(grad)
}

fn backtransform_pair_to_cart(
    sa: &ContractedShell,
    sb: &ContractedShell,
    ao_block: &[f64],
) -> Result<Vec<f64>> {
    let need_a = sa.is_spherical && sa.angular_momentum.0 >= 2;
    let need_b = sb.is_spherical && sb.angular_momentum.0 >= 2;
    if !need_a && !need_b {
        return Ok(ao_block.to_vec());
    }
    let nca = cartesian_tuples(sa.angular_momentum.0).len();
    let ncb = cartesian_tuples(sb.angular_momentum.0).len();
    let na = sa.n_functions();
    let nb = sb.n_functions();

    let ma = if need_a {
        let (rows, cols, m) = cartesian_to_spherical_matrix(sa.angular_momentum.0)?;
        debug_assert_eq!((rows, cols), (na, nca));
        Some(m)
    } else {
        None
    };
    let mb = if need_b {
        let (rows, cols, m) = cartesian_to_spherical_matrix(sb.angular_momentum.0)?;
        debug_assert_eq!((rows, cols), (nb, ncb));
        Some(m)
    } else {
        None
    };

    // ao[i, j] = sum_{ia, ib} M_a[i, ia] M_b[j, ib] cart[ia, ib]
    // => cart_dual[ia, ib] = sum_{i, j} M_a[i, ia] M_b[j, ib] ao[i, j]
    let mut tmp = vec![0.0; nca * nb];
    if let Some(m) = &ma {
        for i in 0..na {
            for ia in 0..nca {
                let w = m[i * nca + ia];
                if w == 0.0 {
                    continue;
                }
                for j in 0..nb {
                    tmp[ia * nb + j] += w * ao_block[i * nb + j];
                }
            }
        }
    } else {
        tmp.copy_from_slice(ao_block);
    }

    let mut cart = vec![0.0; nca * ncb];
    if let Some(m) = &mb {
        for ia in 0..nca {
            for j in 0..nb {
                let val = tmp[ia * nb + j];
                if val == 0.0 {
                    continue;
                }
                for ib in 0..ncb {
                    cart[ia * ncb + ib] += val * m[j * ncb + ib];
                }
            }
        }
    } else {
        cart = tmp;
    }
    Ok(cart)
}

#[inline]
fn kinetic_1d(e: &HermiteE1D, a: usize, b: usize, alpha_b: f64) -> f64 {
    let term1 = alpha_b * ((2 * b + 1) as f64) * e.get(a, b, 0);
    let term2 = -2.0 * alpha_b * alpha_b * e.get(a, b + 2, 0);
    let term3 = if b >= 2 {
        -0.5 * ((b * (b - 1)) as f64) * e.get(a, b - 2, 0)
    } else {
        0.0
    };
    term1 + term2 + term3
}

#[inline]
fn d_hermite_da(e: &HermiteE1D, a: usize, b: usize, t: usize, alpha_a: f64) -> f64 {
    let t_plus = if t <= a + 1 + b {
        2.0 * alpha_a * e.get(a + 1, b, t)
    } else {
        0.0
    };
    let t_minus = if a > 0 && t <= (a - 1) + b {
        (a as f64) * e.get(a - 1, b, t)
    } else {
        0.0
    };
    t_plus - t_minus
}

#[inline]
fn d_hermite_db(e: &HermiteE1D, a: usize, b: usize, t: usize, alpha_b: f64) -> f64 {
    let t_plus = if t <= a + b + 1 {
        2.0 * alpha_b * e.get(a, b + 1, t)
    } else {
        0.0
    };
    let t_minus = if b > 0 && t <= a + (b - 1) {
        (b as f64) * e.get(a, b - 1, t)
    } else {
        0.0
    };
    t_plus - t_minus
}

fn accumulate_shell_pair_1e_grad(
    molecule: &Molecule,
    sa: &ContractedShell,
    sb: &ContractedShell,
    p_cart: &[f64],
    w_cart: &[f64],
    grad: &mut [[f64; 3]],
) {
    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let ncb = tuples_b.len();

    let atom_a = sa.atom_index;
    let atom_b = sb.atom_index;
    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let l_sum_plus_1 = la + lb + 1;

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            let alpha_a = pa.exponent;
            let alpha_b = pb.exponent;
            let p = alpha_a + alpha_b;
            let prefactor_ovlp = (std::f64::consts::PI / p).powf(1.5);
            let prefactor_nuc = 2.0 * std::f64::consts::PI / p;

            let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
            let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
            let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

            let ex = hermite_e_1d(la + 1, lb + 3, alpha_a, alpha_b, a_pos[0], b_pos[0]);
            let ey = hermite_e_1d(la + 1, lb + 3, alpha_a, alpha_b, a_pos[1], b_pos[1]);
            let ez = hermite_e_1d(la + 1, lb + 3, alpha_a, alpha_b, a_pos[2], b_pos[2]);

            let r_tables: Vec<(usize, f64, HermiteCoulombTable)> = molecule
                .atoms
                .iter()
                .enumerate()
                .map(|(atom_c, atom)| {
                    let pc = [
                        px - atom.position_bohr.0[0],
                        py - atom.position_bohr.0[1],
                        pz - atom.position_bohr.0[2],
                    ];
                    (
                        atom_c,
                        atom.nuclear_charge,
                        HermiteCoulombTable::compute(l_sum_plus_1, p, pc),
                    )
                })
                .collect();

            for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
                let norm_a = cartesian_normalization(alpha_a, ax_u, ay_u, az_u);
                let ax = ax_u as usize;
                let ay = ay_u as usize;
                let az = az_u as usize;

                for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                    let k = ia * ncb + ib;
                    let p_val = p_cart[k];
                    let w_val = w_cart[k];
                    if p_val.abs() < 1.0e-18 && w_val.abs() < 1.0e-18 {
                        continue;
                    }
                    let norm_b = cartesian_normalization(alpha_b, bx_u, by_u, bz_u);
                    let coeff = pa.coefficient * pb.coefficient * norm_a * norm_b;
                    let bx = bx_u as usize;
                    let by = by_u as usize;
                    let bz = bz_u as usize;

                    let sx = ex.get(ax, bx, 0);
                    let sy = ey.get(ay, by, 0);
                    let sz = ez.get(az, bz, 0);

                    if atom_a != atom_b {
                        // Overlap + Kinetic wrt A (and equal/opposite wrt B by translational invariance)
                        let dsx_da = d_hermite_da(&ex, ax, bx, 0, alpha_a);
                        let dsy_da = d_hermite_da(&ey, ay, by, 0, alpha_a);
                        let dsz_da = d_hermite_da(&ez, az, bz, 0, alpha_a);

                        let tx = kinetic_1d(&ex, ax, bx, alpha_b);
                        let ty = kinetic_1d(&ey, ay, by, alpha_b);
                        let tz = kinetic_1d(&ez, az, bz, alpha_b);

                        let dtx_da = 2.0 * alpha_a * kinetic_1d(&ex, ax + 1, bx, alpha_b)
                            - if ax > 0 {
                                (ax as f64) * kinetic_1d(&ex, ax - 1, bx, alpha_b)
                            } else {
                                0.0
                            };
                        let dty_da = 2.0 * alpha_a * kinetic_1d(&ey, ay + 1, by, alpha_b)
                            - if ay > 0 {
                                (ay as f64) * kinetic_1d(&ey, ay - 1, by, alpha_b)
                            } else {
                                0.0
                            };
                        let dtz_da = 2.0 * alpha_a * kinetic_1d(&ez, az + 1, bz, alpha_b)
                            - if az > 0 {
                                (az as f64) * kinetic_1d(&ez, az - 1, bz, alpha_b)
                            } else {
                                0.0
                            };

                        let ds_da = [
                            coeff * prefactor_ovlp * dsx_da * sy * sz,
                            coeff * prefactor_ovlp * sx * dsy_da * sz,
                            coeff * prefactor_ovlp * sx * sy * dsz_da,
                        ];
                        let dt_da = [
                            coeff
                                * prefactor_ovlp
                                * (dtx_da * sy * sz + dsx_da * ty * sz + dsx_da * sy * tz),
                            coeff
                                * prefactor_ovlp
                                * (tx * dsy_da * sz + sx * dty_da * sz + sx * dsy_da * tz),
                            coeff
                                * prefactor_ovlp
                                * (tx * sy * dsz_da + sx * ty * dsz_da + sx * sy * dtz_da),
                        ];

                        for q in 0..3 {
                            let d = p_val * dt_da[q] - w_val * ds_da[q];
                            grad[atom_a][q] += d;
                            grad[atom_b][q] -= d;
                        }
                    }

                    // Nuclear attraction V_ne derivatives wrt A, B (Ket/Bra) and C (Hellmann-Feynman)
                    let pw = p_val * coeff * prefactor_nuc;
                    if pw.abs() < 1.0e-18 {
                        continue;
                    }
                    let tmax = ax + bx + 1;
                    let umax = ay + by + 1;
                    let vmax = az + bz + 1;

                    let mut dv_da = [0.0; 3];
                    let mut dv_db = [0.0; 3];

                    for (atom_c, z_c, r_tab) in &r_tables {
                        let scale = pw * z_c;
                        // 1) Hellmann-Feynman derivative wrt nuclear center C
                        let mut hfx = 0.0;
                        let mut hfy = 0.0;
                        let mut hfz = 0.0;
                        for t in 0..=(ax + bx) {
                            let et = ex.get(ax, bx, t);
                            for u in 0..=(ay + by) {
                                let etu = et * ey.get(ay, by, u);
                                for v in 0..=(az + bz) {
                                    let etuv = etu * ez.get(az, bz, v);
                                    if etuv.abs() < 1.0e-18 {
                                        continue;
                                    }
                                    hfx += etuv * r_tab.get(t + 1, u, v);
                                    hfy += etuv * r_tab.get(t, u + 1, v);
                                    hfz += etuv * r_tab.get(t, u, v + 1);
                                }
                            }
                        }
                        grad[*atom_c][0] += scale * hfx;
                        grad[*atom_c][1] += scale * hfy;
                        grad[*atom_c][2] += scale * hfz;

                        // 2) Basis center derivatives wrt A and B for x, y, z
                        // x component: t runs 0..=tmax, u runs 0..=(ay+by), v runs 0..=(az+bz)
                        let mut vx_a = 0.0;
                        let mut vx_b = 0.0;
                        for t in 0..=tmax {
                            let dex_a = d_hermite_da(&ex, ax, bx, t, alpha_a);
                            let dex_b = d_hermite_db(&ex, ax, bx, t, alpha_b);
                            for u in 0..=(ay + by) {
                                let eu = ey.get(ay, by, u);
                                for v in 0..=(az + bz) {
                                    let euv = eu * ez.get(az, bz, v);
                                    let r = r_tab.get(t, u, v);
                                    vx_a -= scale * dex_a * euv * r;
                                    vx_b -= scale * dex_b * euv * r;
                                }
                            }
                        }
                        dv_da[0] += vx_a;
                        dv_db[0] += vx_b;

                        // y component
                        let mut vy_a = 0.0;
                        let mut vy_b = 0.0;
                        for t in 0..=(ax + bx) {
                            let et = ex.get(ax, bx, t);
                            for u in 0..=umax {
                                let dey_a = d_hermite_da(&ey, ay, by, u, alpha_a);
                                let dey_b = d_hermite_db(&ey, ay, by, u, alpha_b);
                                for v in 0..=(az + bz) {
                                    let etv = et * ez.get(az, bz, v);
                                    let r = r_tab.get(t, u, v);
                                    vy_a -= scale * etv * dey_a * r;
                                    vy_b -= scale * etv * dey_b * r;
                                }
                            }
                        }
                        dv_da[1] += vy_a;
                        dv_db[1] += vy_b;

                        // z component
                        let mut vz_a = 0.0;
                        let mut vz_b = 0.0;
                        for t in 0..=(ax + bx) {
                            let et = ex.get(ax, bx, t);
                            for u in 0..=(ay + by) {
                                let etu = et * ey.get(ay, by, u);
                                for v in 0..=vmax {
                                    let dez_a = d_hermite_da(&ez, az, bz, v, alpha_a);
                                    let dez_b = d_hermite_db(&ez, az, bz, v, alpha_b);
                                    let r = r_tab.get(t, u, v);
                                    vz_a -= scale * etu * dez_a * r;
                                    vz_b -= scale * etu * dez_b * r;
                                }
                            }
                        }
                        dv_da[2] += vz_a;
                        dv_db[2] += vz_b;
                    }

                    for q in 0..3 {
                        grad[atom_a][q] += dv_da[q];
                        grad[atom_b][q] += dv_db[q];
                    }
                }
            }
        }
    }
}

/// Contract exact two-electron repulsion integral derivatives with the two-particle density matrix:
/// $$\mathbf{g}_{2\text{e}, A} = \sum_{\mu\nu\lambda\sigma} \Gamma_{\mu\nu\lambda\sigma} \frac{\partial (\mu\nu|\lambda\sigma)}{\partial \mathbf{R}_A}$$
/// where $\Gamma_{\mu\nu\lambda\sigma} = \frac{1}{2} P_{\mu\nu} P_{\lambda\sigma} - \frac{c_X}{4}\sum_{\sigma \in \{\alpha,\beta\}}\left(P^\sigma_{\mu\lambda}P^\sigma_{\nu\sigma} + P^\sigma_{\mu\sigma}P^\sigma_{\nu\lambda}\right)$
/// and $P = P_\alpha + P_\beta$. For RHF/RKS, pass `p_alpha = p_beta = P/2`.
pub fn two_electron_gradient_contraction(
    n_atoms: usize,
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    hf_exchange_fraction: f64,
    eri_threshold: f64,
) -> Result<Vec<[f64; 3]>> {
    two_electron_gradient_contraction_impl(
        n_atoms,
        basis,
        schwarz,
        p_alpha,
        p_beta,
        1.0,
        hf_exchange_fraction,
        None,
        None,
        eri_threshold,
    )
}

/// Evaluate exact nuclear gradient contraction for a separable HF/KS density plus an arbitrary
/// symmetric AO non-separable 2-particle density tensor $\Gamma^{\text{nonsep}}_{\mu\nu\lambda\sigma}$
/// (`n_basis^4` flat row-major where $E_2^{\text{nonsep}} = \sum_{\mu\nu\lambda\sigma} \Gamma^{\text{nonsep}}_{\mu\nu\lambda\sigma} (\mu\nu|\lambda\sigma)$).
#[allow(clippy::too_many_arguments)]
pub fn two_electron_gradient_contraction_with_2pdm(
    n_atoms: usize,
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    hf_exchange_fraction: f64,
    nonsep_2pdm: Option<&[f64]>,
    eri_threshold: f64,
) -> Result<Vec<[f64; 3]>> {
    two_electron_gradient_contraction_impl(
        n_atoms,
        basis,
        schwarz,
        p_alpha,
        p_beta,
        1.0,
        hf_exchange_fraction,
        None,
        nonsep_2pdm,
        eri_threshold,
    )
}

/// Range-separated hybrid two-electron nuclear gradient contraction combining full Coulomb +
/// short-range `cx_sr` exact exchange plus `(cx_lr - cx_sr)` long-range $\text{erf}(\omega r_{12})/r_{12}$ exchange.
#[allow(clippy::too_many_arguments)]
pub fn two_electron_gradient_contraction_rsh(
    n_atoms: usize,
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    cx_sr: f64,
    cx_lr: f64,
    omega: f64,
    eri_threshold: f64,
) -> Result<Vec<[f64; 3]>> {
    let mut grad = two_electron_gradient_contraction_impl(
        n_atoms,
        basis,
        schwarz,
        p_alpha,
        p_beta,
        1.0,
        cx_sr,
        None,
        None,
        eri_threshold,
    )?;
    let lr_delta = cx_lr - cx_sr;
    if lr_delta.abs() > 1.0e-15 && omega > 0.0 {
        let g_lr = two_electron_gradient_contraction_impl(
            n_atoms,
            basis,
            schwarz,
            p_alpha,
            p_beta,
            0.0,
            lr_delta,
            Some(omega),
            None,
            eri_threshold,
        )?;
        for a in 0..n_atoms {
            grad[a][0] += g_lr[a][0];
            grad[a][1] += g_lr[a][1];
            grad[a][2] += g_lr[a][2];
        }
    }
    Ok(grad)
}

#[allow(clippy::too_many_arguments)]
struct GradPrimPair {
    p: f64,
    inv_p: f64,
    px: f64,
    py: f64,
    pz: f64,
    alpha_a: f64,
    alpha_b: f64,
    bound: f64,
    ex: Vec<f64>,
    ey: Vec<f64>,
    ez: Vec<f64>,
    norms: Vec<f64>,
}

struct GradShellPairData {
    j_dim: usize,
    t_dim: usize,
    prims: Vec<GradPrimPair>,
}

struct GradShellPairTable {
    ns: usize,
    pairs: Vec<GradShellPairData>,
}

impl GradShellPairTable {
    fn build(basis: &BasisSet, tuples_per_shell: &[Vec<[u8; 3]>]) -> Self {
        let ns = basis.shells.len();
        let mut pairs = Vec::with_capacity(ns * ns);
        let mut ex_buf = Vec::new();
        let mut ey_buf = Vec::new();
        let mut ez_buf = Vec::new();
        for i in 0..ns {
            let sa = &basis.shells[i];
            let la = sa.angular_momentum.0 as usize;
            let a_pos = sa.center_bohr.0;
            let tuples_a = &tuples_per_shell[i];
            let nca = tuples_a.len();
            for j in 0..ns {
                let sb = &basis.shells[j];
                let lb = sb.angular_momentum.0 as usize;
                let b_pos = sb.center_bohr.0;
                let tuples_b = &tuples_per_shell[j];
                let ncb = tuples_b.len();
                let j_dim = (lb + 1) + 1;
                let t_dim = (la + 1) + (lb + 1) + 1;
                let mut prims = Vec::with_capacity(sa.primitives.len() * sb.primitives.len());
                for pa in &sa.primitives {
                    for pb in &sb.primitives {
                        let p = pa.exponent + pb.exponent;
                        let inv_p = 1.0 / p;
                        let px = (pa.exponent * a_pos[0] + pb.exponent * b_pos[0]) * inv_p;
                        let py = (pa.exponent * a_pos[1] + pb.exponent * b_pos[1]) * inv_p;
                        let pz = (pa.exponent * a_pos[2] + pb.exponent * b_pos[2]) * inv_p;
                        hermite_e_1d_into(
                            la + 1,
                            lb + 1,
                            pa.exponent,
                            pb.exponent,
                            a_pos[0],
                            b_pos[0],
                            &mut ex_buf,
                        );
                        hermite_e_1d_into(
                            la + 1,
                            lb + 1,
                            pa.exponent,
                            pb.exponent,
                            a_pos[1],
                            b_pos[1],
                            &mut ey_buf,
                        );
                        hermite_e_1d_into(
                            la + 1,
                            lb + 1,
                            pa.exponent,
                            pb.exponent,
                            a_pos[2],
                            b_pos[2],
                            &mut ez_buf,
                        );
                        let wab = pa.coefficient * pb.coefficient;
                        let mut norms = Vec::with_capacity(nca * ncb);
                        let mut max_n = 0.0_f64;
                        for &[ax, ay, az] in tuples_a {
                            let na = cartesian_normalization(pa.exponent, ax, ay, az);
                            for &[bx, by, bz] in tuples_b {
                                let nb = cartesian_normalization(pb.exponent, bx, by, bz);
                                let w = wab * na * nb;
                                max_n = max_n.max(w.abs());
                                norms.push(w);
                            }
                        }
                        let rab2 = (a_pos[0] - b_pos[0]).powi(2)
                            + (a_pos[1] - b_pos[1]).powi(2)
                            + (a_pos[2] - b_pos[2]).powi(2);
                        let mu = pa.exponent * pb.exponent * inv_p;
                        let bound = max_n * (-mu * rab2).exp();
                        prims.push(GradPrimPair {
                            p,
                            inv_p,
                            px,
                            py,
                            pz,
                            alpha_a: pa.exponent,
                            alpha_b: pb.exponent,
                            bound,
                            ex: ex_buf.clone(),
                            ey: ey_buf.clone(),
                            ez: ez_buf.clone(),
                            norms,
                        });
                    }
                }
                pairs.push(GradShellPairData {
                    j_dim,
                    t_dim,
                    prims,
                });
            }
        }
        Self { ns, pairs }
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> &GradShellPairData {
        &self.pairs[i * self.ns + j]
    }
}

#[derive(Default)]
struct GradEriScratch {
    gamma_ao: Vec<f64>,
    gamma_cart: Vec<f64>,
    g_ab: Vec<f64>,
    cd_herm: Vec<f64>,
    r_scratch: HermiteRScratch,
    tmp_a: Vec<f64>,
    tmp_b: Vec<f64>,
}

#[inline]
fn d_hermite_da_slice(
    e: &[f64],
    j_dim: usize,
    t_dim: usize,
    a: usize,
    b: usize,
    t: usize,
    alpha_a: f64,
) -> f64 {
    let t_plus = if t <= a + 1 + b {
        2.0 * alpha_a * e[((a + 1) * j_dim + b) * t_dim + t]
    } else {
        0.0
    };
    let t_minus = if a > 0 && t <= (a - 1) + b {
        (a as f64) * e[((a - 1) * j_dim + b) * t_dim + t]
    } else {
        0.0
    };
    t_plus - t_minus
}

#[inline]
fn d_hermite_db_slice(
    e: &[f64],
    j_dim: usize,
    t_dim: usize,
    a: usize,
    b: usize,
    t: usize,
    alpha_b: f64,
) -> f64 {
    let t_plus = if t <= a + b + 1 {
        2.0 * alpha_b * e[(a * j_dim + (b + 1)) * t_dim + t]
    } else {
        0.0
    };
    let t_minus = if b > 0 && t <= a + (b - 1) {
        (b as f64) * e[(a * j_dim + (b - 1)) * t_dim + t]
    } else {
        0.0
    };
    t_plus - t_minus
}

#[allow(clippy::too_many_arguments)]
fn two_electron_gradient_contraction_impl(
    n_atoms: usize,
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    coul_scale: f64,
    hf_exchange_fraction: f64,
    omega: Option<f64>,
    nonsep_2pdm: Option<&[f64]>,
    eri_threshold: f64,
) -> Result<Vec<[f64; 3]>> {
    let n = basis.n_basis();
    let ns = basis.shells.len();
    let mut p_tot = vec![0.0; n * n];
    for (idx, val) in p_tot.iter_mut().enumerate() {
        let r = idx / n;
        let c = idx % n;
        *val = p_alpha.get(r, c) + p_beta.get(r, c);
    }

    let max_d = p_tot
        .iter()
        .fold(0.0_f64, |acc, &x| acc.max(x.abs()))
        .max(1.0);
    let gate_denom = max_d * max_d;

    // Density-weighted shell-pair upper bounds for screening (when nonsep_2pdm is absent)
    let mut p_tot_shell_max = vec![0.0_f64; ns * ns];
    let mut p_spin_shell_max = vec![0.0_f64; ns * ns];
    for i in 0..ns {
        let oi = basis.shell_ao_offsets[i];
        let ni = basis.shells[i].n_functions();
        for j in 0..=i {
            let oj = basis.shell_ao_offsets[j];
            let nj = basis.shells[j].n_functions();
            let mut m_tot = 0.0_f64;
            let mut m_spin = 0.0_f64;
            for a in 0..ni {
                let p = oi + a;
                for b in 0..nj {
                    let q = oj + b;
                    m_tot = m_tot.max(p_tot[p * n + q].abs());
                    m_spin = m_spin.max(p_alpha.get(p, q).abs() + p_beta.get(p, q).abs());
                }
            }
            p_tot_shell_max[i * ns + j] = m_tot;
            p_tot_shell_max[j * ns + i] = m_tot;
            p_spin_shell_max[i * ns + j] = m_spin;
            p_spin_shell_max[j * ns + i] = m_spin;
        }
    }

    let use_density_screening = nonsep_2pdm.is_none();
    let mut quartets = Vec::new();
    for i in 0..ns {
        for j in 0..=i {
            let ij = i * (i + 1) / 2 + j;
            let q_ij = schwarz.get(i, j);
            if q_ij * schwarz.max_q * gate_denom < eri_threshold {
                continue;
            }
            let p_ij_tot = p_tot_shell_max[i * ns + j];
            for k in 0..ns {
                for l in 0..=k {
                    let kl = k * (k + 1) / 2 + l;
                    if kl > ij {
                        continue;
                    }
                    let ai = basis.shells[i].atom_index;
                    let aj = basis.shells[j].atom_index;
                    let ak = basis.shells[k].atom_index;
                    let al = basis.shells[l].atom_index;
                    // By translational invariance, shell quartets with all 4 shells on the same atom have zero nuclear gradient
                    if ai == aj && aj == ak && ak == al {
                        continue;
                    }
                    let q_prod = q_ij * schwarz.get(k, l);
                    if q_prod * gate_denom < eri_threshold {
                        continue;
                    }
                    if use_density_screening {
                        let coul_b =
                            4.0 * coul_scale.abs() * p_ij_tot * p_tot_shell_max[k * ns + l];
                        let exch_b = 2.0
                            * hf_exchange_fraction.abs()
                            * (p_spin_shell_max[i * ns + k] * p_spin_shell_max[j * ns + l]
                                + p_spin_shell_max[i * ns + l] * p_spin_shell_max[j * ns + k]);
                        if q_prod * (coul_b + exch_b).max(1.0e-18) < eri_threshold * 1.0e-3 {
                            continue;
                        }
                    }
                    quartets.push((i, j, k, l));
                }
            }
        }
    }

    let tuples_per_shell: Vec<Vec<[u8; 3]>> = basis
        .shells
        .iter()
        .map(|s| cartesian_tuples(s.angular_momentum.0))
        .collect();
    let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                cartesian_to_spherical_matrix(s.angular_momentum.0).ok()
            } else {
                None
            }
        })
        .collect();
    let pair_table = GradShellPairTable::build(basis, &tuples_per_shell);

    let (grad_total, _scratch_final) = quartets
        .into_par_iter()
        .try_fold(
            || (vec![[0.0; 3]; n_atoms], GradEriScratch::default()),
            |(mut g_acc, mut scratch), (i, j, k, l)| -> Result<(Vec<[f64; 3]>, GradEriScratch)> {
                quantum_types::check_cancelled(None)?;
                accumulate_quartet_2e_grad_fast(
                    basis,
                    &pair_table,
                    &tuples_per_shell,
                    &sph_mats,
                    (i, j, k, l),
                    &p_tot,
                    p_alpha,
                    p_beta,
                    n,
                    coul_scale,
                    hf_exchange_fraction,
                    omega,
                    nonsep_2pdm,
                    &mut g_acc,
                    &mut scratch,
                )?;
                Ok((g_acc, scratch))
            },
        )
        .try_reduce(
            || (vec![[0.0; 3]; n_atoms], GradEriScratch::default()),
            |(mut a, sc), (b, _)| {
                for idx in 0..n_atoms {
                    a[idx][0] += b[idx][0];
                    a[idx][1] += b[idx][1];
                    a[idx][2] += b[idx][2];
                }
                Ok((a, sc))
            },
        )?;

    Ok(grad_total)
}

#[allow(clippy::too_many_arguments)]
fn accumulate_quartet_2e_grad_fast(
    basis: &BasisSet,
    pair_table: &GradShellPairTable,
    tuples_per_shell: &[Vec<[u8; 3]>],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    (i, j, k, l): (usize, usize, usize, usize),
    p_tot: &[f64],
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    n: usize,
    coul_scale: f64,
    cx: f64,
    omega: Option<f64>,
    nonsep_2pdm: Option<&[f64]>,
    grad: &mut [[f64; 3]],
    scratch: &mut GradEriScratch,
) -> Result<()> {
    let sa = &basis.shells[i];
    let sb = &basis.shells[j];
    let sc = &basis.shells[k];
    let sd = &basis.shells[l];

    let oi = basis.shell_ao_offsets[i];
    let oj = basis.shell_ao_offsets[j];
    let ok = basis.shell_ao_offsets[k];
    let ol = basis.shell_ao_offsets[l];

    let ni = sa.n_functions();
    let nj = sb.n_functions();
    let nk = sc.n_functions();
    let nl = sd.n_functions();

    let ij_eq = i == j;
    let kl_eq = k == l;
    let ij_kl_eq = (i == k) && (j == l);

    let ao_len = ni * nj * nk * nl;
    if scratch.gamma_ao.len() < ao_len {
        scratch.gamma_ao.resize(ao_len, 0.0);
    }
    scratch.gamma_ao[..ao_len].fill(0.0);
    let mut max_gamma = 0.0_f64;
    let half_cx_half = 0.25 * cx;

    for a in 0..ni {
        let p = oi + a;
        for b in 0..nj {
            let q = oj + b;
            if ij_eq && q > p {
                continue;
            }
            let pq = p * (p + 1) / 2 + q;
            let pq_deg = if p == q { 1.0 } else { 2.0 };
            for c in 0..nk {
                let r = ok + c;
                for d in 0..nl {
                    let s = ol + d;
                    if kl_eq && s > r {
                        continue;
                    }
                    let rs = r * (r + 1) / 2 + s;
                    if ij_kl_eq && rs > pq {
                        continue;
                    }
                    let rs_deg = if r == s { 1.0 } else { 2.0 };
                    let pair_deg = if p == r && q == s { 1.0 } else { 2.0 };
                    let mult = pq_deg * rs_deg * pair_deg;

                    let coul = if coul_scale != 0.0 {
                        0.5 * coul_scale * p_tot[p * n + q] * p_tot[r * n + s]
                    } else {
                        0.0
                    };
                    let exch = if cx != 0.0 {
                        half_cx_half
                            * (p_alpha.get(p, r) * p_alpha.get(q, s)
                                + p_alpha.get(p, s) * p_alpha.get(q, r)
                                + p_beta.get(p, r) * p_beta.get(q, s)
                                + p_beta.get(p, s) * p_beta.get(q, r))
                    } else {
                        0.0
                    };
                    let mut val = mult * (coul - exch);
                    if let Some(g2) = nonsep_2pdm {
                        let orbit = [
                            (p, q, r, s),
                            (q, p, r, s),
                            (p, q, s, r),
                            (q, p, s, r),
                            (r, s, p, q),
                            (s, r, p, q),
                            (r, s, q, p),
                            (s, r, q, p),
                        ];
                        for idx in 0..8 {
                            let tup = orbit[idx];
                            if !orbit[..idx].contains(&tup) {
                                val += g2[((tup.0 * n + tup.1) * n + tup.2) * n + tup.3];
                            }
                        }
                    }
                    max_gamma = max_gamma.max(val.abs());
                    scratch.gamma_ao[((a * nj + b) * nk + c) * nl + d] = val;
                }
            }
        }
    }

    if max_gamma < 1.0e-18 {
        return Ok(());
    }

    backtransform_quartet_to_cart_into(
        [sa, sb, sc, sd],
        [
            sph_mats[i].as_ref(),
            sph_mats[j].as_ref(),
            sph_mats[k].as_ref(),
            sph_mats[l].as_ref(),
        ],
        &scratch.gamma_ao[..ao_len],
        &mut scratch.gamma_cart,
        &mut scratch.tmp_a,
        &mut scratch.tmp_b,
    );

    let tuples_a = &tuples_per_shell[i];
    let tuples_b = &tuples_per_shell[j];
    let tuples_c = &tuples_per_shell[k];
    let tuples_d = &tuples_per_shell[l];
    let ncb = tuples_b.len();
    let ncc = tuples_c.len();
    let ncd = tuples_d.len();
    let ncd_pair = ncc * ncd;

    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let lc = sc.angular_momentum.0 as usize;
    let ld = sd.angular_momentum.0 as usize;

    let dim_ab = la + lb + 2;
    let n_tuv_ab = dim_ab * dim_ab * dim_ab;
    let dim_cd = lc + ld + 2;
    let n_tuv_cd = dim_cd * dim_cd * dim_cd;
    let l_tot = la + lb + lc + ld + 1;

    let pair_ab = pair_table.get(i, j);
    let pair_cd = pair_table.get(k, l);
    let jab = pair_ab.j_dim;
    let tab = pair_ab.t_dim;
    let jcd = pair_cd.j_dim;
    let tcd = pair_cd.t_dim;

    let g_ab_len = 7 * n_tuv_ab * ncd_pair;
    if scratch.g_ab.len() < g_ab_len {
        scratch.g_ab.resize(g_ab_len, 0.0);
    }
    let cd_herm_len = 4 * n_tuv_cd;
    if scratch.cd_herm.len() < cd_herm_len {
        scratch.cd_herm.resize(cd_herm_len, 0.0);
    }

    let mut d_a = [0.0; 3];
    let mut d_b = [0.0; 3];
    let mut d_c = [0.0; 3];

    for ab in &pair_ab.prims {
        scratch.g_ab[..g_ab_len].fill(0.0);
        for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
            let ax = ax_u as usize;
            let ay = ay_u as usize;
            let az = az_u as usize;
            for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                let w_norm = ab.norms[ia * ncb + ib];
                if w_norm.abs() < 1.0e-22 {
                    continue;
                }
                let ab_off = (ia * ncb + ib) * ncd_pair;
                let g_slice = &scratch.gamma_cart[ab_off..ab_off + ncd_pair];
                if g_slice.iter().all(|&x| x.abs() < 1.0e-18) {
                    continue;
                }
                let bx = bx_u as usize;
                let by = by_u as usize;
                let bz = bz_u as usize;

                for t in 0..=(ax + bx + 1) {
                    let ex0 = if t <= ax + bx {
                        ab.ex[(ax * jab + bx) * tab + t]
                    } else {
                        0.0
                    };
                    let dax = d_hermite_da_slice(&ab.ex, jab, tab, ax, bx, t, ab.alpha_a);
                    let dbx = d_hermite_db_slice(&ab.ex, jab, tab, ax, bx, t, ab.alpha_b);
                    for u in 0..=(ay + by + 1) {
                        let ey0 = if u <= ay + by {
                            ab.ey[(ay * jab + by) * tab + u]
                        } else {
                            0.0
                        };
                        let day = d_hermite_da_slice(&ab.ey, jab, tab, ay, by, u, ab.alpha_a);
                        let dby = d_hermite_db_slice(&ab.ey, jab, tab, ay, by, u, ab.alpha_b);
                        for v in 0..=(az + bz + 1) {
                            let ez0 = if v <= az + bz {
                                ab.ez[(az * jab + bz) * tab + v]
                            } else {
                                0.0
                            };
                            let daz = d_hermite_da_slice(&ab.ez, jab, tab, az, bz, v, ab.alpha_a);
                            let dbz = d_hermite_db_slice(&ab.ez, jab, tab, az, bz, v, ab.alpha_b);

                            let vals = [
                                w_norm * ex0 * ey0 * ez0,
                                w_norm * dax * ey0 * ez0,
                                w_norm * ex0 * day * ez0,
                                w_norm * ex0 * ey0 * daz,
                                w_norm * dbx * ey0 * ez0,
                                w_norm * ex0 * dby * ez0,
                                w_norm * ex0 * ey0 * dbz,
                            ];
                            let tuv = (t * dim_ab + u) * dim_ab + v;
                            for (k_ab, &wk) in vals.iter().enumerate() {
                                if wk.abs() < 1.0e-20 {
                                    continue;
                                }
                                let dst = &mut scratch.g_ab[(k_ab * n_tuv_ab + tuv) * ncd_pair
                                    ..(k_ab * n_tuv_ab + tuv + 1) * ncd_pair];
                                for icd in 0..ncd_pair {
                                    dst[icd] += wk * g_slice[icd];
                                }
                            }
                        }
                    }
                }
            }
        }

        for cd in &pair_cd.prims {
            let pq = ab.p + cd.p;
            let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
            if max_gamma * ab.bound * cd.bound * prefactor < 1.0e-20 {
                continue;
            }
            let rho = ab.p * cd.p / pq;
            let p_minus_q = [ab.px - cd.px, ab.py - cd.py, ab.pz - cd.pz];
            let r_dim = match omega {
                Some(w) => HermiteCoulombTable::compute_erf_attenuated_into(
                    l_tot,
                    rho,
                    p_minus_q,
                    w,
                    &mut scratch.r_scratch,
                ),
                None => {
                    HermiteCoulombTable::compute_into(l_tot, rho, p_minus_q, &mut scratch.r_scratch)
                }
            };
            let r_data = &scratch.r_scratch.r0;

            for (ic, &[cx_u, cy_u, cz_u]) in tuples_c.iter().enumerate() {
                let cx_i = cx_u as usize;
                let cy_i = cy_u as usize;
                let cz_i = cz_u as usize;
                for (id, &[dx_u, dy_u, dz_u]) in tuples_d.iter().enumerate() {
                    let w_cd = prefactor * cd.norms[ic * ncd + id];
                    let icd = ic * ncd + id;
                    let dx_i = dx_u as usize;
                    let dy_i = dy_u as usize;
                    let dz_i = dz_u as usize;

                    scratch.cd_herm[..cd_herm_len].fill(0.0);
                    for tau in 0..=(cx_i + dx_i + 1) {
                        let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                        let e0 = if tau <= cx_i + dx_i {
                            sign_t * cd.ex[(cx_i * jcd + dx_i) * tcd + tau]
                        } else {
                            0.0
                        };
                        let dcx = sign_t
                            * d_hermite_da_slice(&cd.ex, jcd, tcd, cx_i, dx_i, tau, cd.alpha_a);
                        for nu in 0..=(cy_i + dy_i + 1) {
                            let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                            let f0 = if nu <= cy_i + dy_i {
                                sign_u * cd.ey[(cy_i * jcd + dy_i) * tcd + nu]
                            } else {
                                0.0
                            };
                            let dcy = sign_u
                                * d_hermite_da_slice(&cd.ey, jcd, tcd, cy_i, dy_i, nu, cd.alpha_a);
                            for phi in 0..=(cz_i + dz_i + 1) {
                                let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                                let g0 = if phi <= cz_i + dz_i {
                                    sign_v * cd.ez[(cz_i * jcd + dz_i) * tcd + phi]
                                } else {
                                    0.0
                                };
                                let dcz = sign_v
                                    * d_hermite_da_slice(
                                        &cd.ez, jcd, tcd, cz_i, dz_i, phi, cd.alpha_a,
                                    );
                                let off = (tau * dim_cd + nu) * dim_cd + phi;
                                scratch.cd_herm[off] = w_cd * e0 * f0 * g0;
                                scratch.cd_herm[n_tuv_cd + off] = w_cd * dcx * f0 * g0;
                                scratch.cd_herm[2 * n_tuv_cd + off] = w_cd * e0 * dcy * g0;
                                scratch.cd_herm[3 * n_tuv_cd + off] = w_cd * e0 * f0 * dcz;
                            }
                        }
                    }

                    for t in 0..dim_ab {
                        for u in 0..=(la + lb + 1 - t) {
                            for v in 0..=(la + lb + 1 - t - u) {
                                let tuv = (t * dim_ab + u) * dim_ab + v;
                                let g0_val = scratch.g_ab[tuv * ncd_pair + icd];
                                let ga_x = scratch.g_ab[(n_tuv_ab + tuv) * ncd_pair + icd];
                                let ga_y = scratch.g_ab[(2 * n_tuv_ab + tuv) * ncd_pair + icd];
                                let ga_z = scratch.g_ab[(3 * n_tuv_ab + tuv) * ncd_pair + icd];
                                let gb_x = scratch.g_ab[(4 * n_tuv_ab + tuv) * ncd_pair + icd];
                                let gb_y = scratch.g_ab[(5 * n_tuv_ab + tuv) * ncd_pair + icd];
                                let gb_z = scratch.g_ab[(6 * n_tuv_ab + tuv) * ncd_pair + icd];

                                let need_ab = (ga_x.abs()
                                    + ga_y.abs()
                                    + ga_z.abs()
                                    + gb_x.abs()
                                    + gb_y.abs()
                                    + gb_z.abs())
                                    > 1.0e-20;
                                let need_c = g0_val.abs() > 1.0e-20;
                                if !need_ab && !need_c {
                                    continue;
                                }

                                let mut r_c0 = 0.0;
                                let mut r_cx = 0.0;
                                let mut r_cy = 0.0;
                                let mut r_cz = 0.0;
                                let max_tau = (cx_i + dx_i + 1).min(l_tot - t - u - v);
                                for tau in 0..=max_tau {
                                    let max_nu = (cy_i + dy_i + 1).min(l_tot - t - u - v - tau);
                                    for nu in 0..=max_nu {
                                        let max_phi =
                                            (cz_i + dz_i + 1).min(l_tot - t - u - v - tau - nu);
                                        let r_base = ((t + tau) * r_dim + (u + nu)) * r_dim + v;
                                        let c_base = (tau * dim_cd + nu) * dim_cd;
                                        for phi in 0..=max_phi {
                                            let r = r_data[r_base + phi];
                                            let off = c_base + phi;
                                            if need_ab {
                                                r_c0 += scratch.cd_herm[off] * r;
                                            }
                                            if need_c {
                                                r_cx += scratch.cd_herm[n_tuv_cd + off] * r;
                                                r_cy += scratch.cd_herm[2 * n_tuv_cd + off] * r;
                                                r_cz += scratch.cd_herm[3 * n_tuv_cd + off] * r;
                                            }
                                        }
                                    }
                                }

                                d_a[0] += ga_x * r_c0;
                                d_a[1] += ga_y * r_c0;
                                d_a[2] += ga_z * r_c0;
                                d_b[0] += gb_x * r_c0;
                                d_b[1] += gb_y * r_c0;
                                d_b[2] += gb_z * r_c0;
                                d_c[0] += g0_val * r_cx;
                                d_c[1] += g0_val * r_cy;
                                d_c[2] += g0_val * r_cz;
                            }
                        }
                    }
                }
            }
        }
    }

    let atom_a = sa.atom_index;
    let atom_b = sb.atom_index;
    let atom_c = sc.atom_index;
    let atom_d = sd.atom_index;
    for q in 0..3 {
        let d_d = -(d_a[q] + d_b[q] + d_c[q]);
        grad[atom_a][q] += d_a[q];
        grad[atom_b][q] += d_b[q];
        grad[atom_c][q] += d_c[q];
        grad[atom_d][q] += d_d;
    }

    Ok(())
}

fn backtransform_quartet_to_cart_into(
    shells: [&ContractedShell; 4],
    sph_mats: [Option<&(usize, usize, Vec<f64>)>; 4],
    ao: &[f64],
    out: &mut Vec<f64>,
    tmp_a: &mut Vec<f64>,
    tmp_b: &mut Vec<f64>,
) {
    let nin = [
        shells[0].n_functions(),
        shells[1].n_functions(),
        shells[2].n_functions(),
        shells[3].n_functions(),
    ];
    if sph_mats.iter().all(Option::is_none) {
        if out.len() < ao.len() {
            out.resize(ao.len(), 0.0);
        }
        out[..ao.len()].copy_from_slice(ao);
        return;
    }
    let ncart = [
        sph_mats[0].map_or(nin[0], |m| m.1),
        sph_mats[1].map_or(nin[1], |m| m.1),
        sph_mats[2].map_or(nin[2], |m| m.1),
        sph_mats[3].map_or(nin[3], |m| m.1),
    ];

    // Axis 0 -> tmp_a
    let rest0 = nin[1] * nin[2] * nin[3];
    if let Some((_, cols, m0)) = sph_mats[0] {
        let len = cols * rest0;
        if tmp_a.len() < len {
            tmp_a.resize(len, 0.0);
        }
        tmp_a[..len].fill(0.0);
        for i in 0..nin[0] {
            let s_row = &ao[i * rest0..(i + 1) * rest0];
            for o in 0..*cols {
                let w = m0[i * cols + o];
                if w != 0.0 {
                    let d_row = &mut tmp_a[o * rest0..(o + 1) * rest0];
                    for r in 0..rest0 {
                        d_row[r] += w * s_row[r];
                    }
                }
            }
        }
    } else {
        if tmp_a.len() < ao.len() {
            tmp_a.resize(ao.len(), 0.0);
        }
        tmp_a[..ao.len()].copy_from_slice(ao);
    }

    // Axis 1: tmp_a -> tmp_b
    let len1 = ncart[0] * ncart[1] * nin[2] * nin[3];
    if let Some((_, cols, m1)) = sph_mats[1] {
        if tmp_b.len() < len1 {
            tmp_b.resize(len1, 0.0);
        }
        tmp_b[..len1].fill(0.0);
        let inner = nin[2] * nin[3];
        for a in 0..ncart[0] {
            for i in 0..nin[1] {
                let s_base = (a * nin[1] + i) * inner;
                for o in 0..*cols {
                    let w = m1[i * cols + o];
                    if w != 0.0 {
                        let d_base = (a * *cols + o) * inner;
                        for r in 0..inner {
                            tmp_b[d_base + r] += w * tmp_a[s_base + r];
                        }
                    }
                }
            }
        }
    } else {
        if tmp_b.len() < len1 {
            tmp_b.resize(len1, 0.0);
        }
        tmp_b[..len1].copy_from_slice(&tmp_a[..len1]);
    }

    // Axis 2: tmp_b -> tmp_a
    let len2 = ncart[0] * ncart[1] * ncart[2] * nin[3];
    if let Some((_, cols, m2)) = sph_mats[2] {
        if tmp_a.len() < len2 {
            tmp_a.resize(len2, 0.0);
        }
        tmp_a[..len2].fill(0.0);
        let outer = ncart[0] * ncart[1];
        let inner = nin[3];
        for a in 0..outer {
            for i in 0..nin[2] {
                let s_base = (a * nin[2] + i) * inner;
                for o in 0..*cols {
                    let w = m2[i * cols + o];
                    if w != 0.0 {
                        let d_base = (a * *cols + o) * inner;
                        for r in 0..inner {
                            tmp_a[d_base + r] += w * tmp_b[s_base + r];
                        }
                    }
                }
            }
        }
    } else {
        if tmp_a.len() < len2 {
            tmp_a.resize(len2, 0.0);
        }
        tmp_a[..len2].copy_from_slice(&tmp_b[..len2]);
    }

    // Axis 3: tmp_a -> out
    let len3 = ncart[0] * ncart[1] * ncart[2] * ncart[3];
    if out.len() < len3 {
        out.resize(len3, 0.0);
    }
    if let Some((_, cols, m3)) = sph_mats[3] {
        out[..len3].fill(0.0);
        let outer = ncart[0] * ncart[1] * ncart[2];
        for a in 0..outer {
            let s_base = a * nin[3];
            let d_base = a * *cols;
            for i in 0..nin[3] {
                let sval = tmp_a[s_base + i];
                if sval != 0.0 {
                    for o in 0..*cols {
                        out[d_base + o] += m3[i * cols + o] * sval;
                    }
                }
            }
        }
    } else {
        out[..len3].copy_from_slice(&tmp_a[..len3]);
    }
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn two_electron_gradient_contraction_ref(
    n_atoms: usize,
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    coul_scale: f64,
    hf_exchange_fraction: f64,
    omega: Option<f64>,
    nonsep_2pdm: Option<&[f64]>,
    eri_threshold: f64,
) -> Result<Vec<[f64; 3]>> {
    let n = basis.n_basis();
    let ns = basis.shells.len();
    let mut p_tot = vec![0.0; n * n];
    for (idx, val) in p_tot.iter_mut().enumerate() {
        let r = idx / n;
        let c = idx % n;
        *val = p_alpha.get(r, c) + p_beta.get(r, c);
    }

    let max_d = p_tot
        .iter()
        .fold(0.0_f64, |acc, &x| acc.max(x.abs()))
        .max(1.0);
    let gate_denom = max_d * max_d;

    let mut quartets = Vec::new();
    for i in 0..ns {
        for j in 0..=i {
            let ij = i * (i + 1) / 2 + j;
            let q_ij = schwarz.get(i, j);
            if q_ij * schwarz.max_q * gate_denom < eri_threshold {
                continue;
            }
            for k in 0..ns {
                for l in 0..=k {
                    let kl = k * (k + 1) / 2 + l;
                    if kl > ij {
                        continue;
                    }
                    let ai = basis.shells[i].atom_index;
                    let aj = basis.shells[j].atom_index;
                    let ak = basis.shells[k].atom_index;
                    let al = basis.shells[l].atom_index;
                    if ai == aj && aj == ak && ak == al {
                        continue;
                    }
                    if q_ij * schwarz.get(k, l) * gate_denom >= eri_threshold {
                        quartets.push((i, j, k, l));
                    }
                }
            }
        }
    }

    let grad_total = quartets
        .into_par_iter()
        .try_fold(
            || vec![[0.0; 3]; n_atoms],
            |mut g_acc, (i, j, k, l)| -> Result<Vec<[f64; 3]>> {
                quantum_types::check_cancelled(None)?;
                accumulate_quartet_2e_grad(
                    basis,
                    (i, j, k, l),
                    &p_tot,
                    p_alpha,
                    p_beta,
                    n,
                    coul_scale,
                    hf_exchange_fraction,
                    omega,
                    nonsep_2pdm,
                    &mut g_acc,
                )?;
                Ok(g_acc)
            },
        )
        .try_reduce(
            || vec![[0.0; 3]; n_atoms],
            |mut a, b| {
                for idx in 0..n_atoms {
                    a[idx][0] += b[idx][0];
                    a[idx][1] += b[idx][1];
                    a[idx][2] += b[idx][2];
                }
                Ok(a)
            },
        )?;

    Ok(grad_total)
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn accumulate_quartet_2e_grad(
    basis: &BasisSet,
    (i, j, k, l): (usize, usize, usize, usize),
    p_tot: &[f64],
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    n: usize,
    coul_scale: f64,
    cx: f64,
    omega: Option<f64>,
    nonsep_2pdm: Option<&[f64]>,
    grad: &mut [[f64; 3]],
) -> Result<()> {
    let sa = &basis.shells[i];
    let sb = &basis.shells[j];
    let sc = &basis.shells[k];
    let sd = &basis.shells[l];

    let oi = basis.shell_ao_offsets[i];
    let oj = basis.shell_ao_offsets[j];
    let ok = basis.shell_ao_offsets[k];
    let ol = basis.shell_ao_offsets[l];

    let ni = sa.n_functions();
    let nj = sb.n_functions();
    let nk = sc.n_functions();
    let nl = sd.n_functions();

    let ij_eq = i == j;
    let kl_eq = k == l;
    let ij_kl_eq = (i == k) && (j == l);

    let mut gamma_ao = vec![0.0; ni * nj * nk * nl];
    let mut max_gamma = 0.0_f64;
    let half_cx_half = 0.25 * cx;

    for a in 0..ni {
        let p = oi + a;
        for b in 0..nj {
            let q = oj + b;
            if ij_eq && q > p {
                continue;
            }
            let pq = p * (p + 1) / 2 + q;
            let pq_deg = if p == q { 1.0 } else { 2.0 };
            for c in 0..nk {
                let r = ok + c;
                for d in 0..nl {
                    let s = ol + d;
                    if kl_eq && s > r {
                        continue;
                    }
                    let rs = r * (r + 1) / 2 + s;
                    if ij_kl_eq && rs > pq {
                        continue;
                    }
                    let rs_deg = if r == s { 1.0 } else { 2.0 };
                    let pair_deg = if p == r && q == s { 1.0 } else { 2.0 };
                    let mult = pq_deg * rs_deg * pair_deg;

                    let coul = if coul_scale != 0.0 {
                        0.5 * coul_scale * p_tot[p * n + q] * p_tot[r * n + s]
                    } else {
                        0.0
                    };
                    let exch = if cx != 0.0 {
                        half_cx_half
                            * (p_alpha.get(p, r) * p_alpha.get(q, s)
                                + p_alpha.get(p, s) * p_alpha.get(q, r)
                                + p_beta.get(p, r) * p_beta.get(q, s)
                                + p_beta.get(p, s) * p_beta.get(q, r))
                    } else {
                        0.0
                    };
                    let mut val = mult * (coul - exch);
                    if let Some(g2) = nonsep_2pdm {
                        let orbit = [
                            (p, q, r, s),
                            (q, p, r, s),
                            (p, q, s, r),
                            (q, p, s, r),
                            (r, s, p, q),
                            (s, r, p, q),
                            (r, s, q, p),
                            (s, r, q, p),
                        ];
                        for idx in 0..8 {
                            let tup = orbit[idx];
                            if !orbit[..idx].contains(&tup) {
                                val += g2[((tup.0 * n + tup.1) * n + tup.2) * n + tup.3];
                            }
                        }
                    }
                    max_gamma = max_gamma.max(val.abs());
                    gamma_ao[((a * nj + b) * nk + c) * nl + d] = val;
                }
            }
        }
    }

    if max_gamma < 1.0e-18 {
        return Ok(());
    }

    let gamma_cart = backtransform_quartet_to_cart(sa, sb, sc, sd, &gamma_ao)?;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let tuples_c = cartesian_tuples(sc.angular_momentum.0);
    let tuples_d = cartesian_tuples(sd.angular_momentum.0);
    let _nca = tuples_a.len();
    let ncb = tuples_b.len();
    let ncc = tuples_c.len();
    let ncd = tuples_d.len();

    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let lc = sc.angular_momentum.0 as usize;
    let ld = sd.angular_momentum.0 as usize;

    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let c_pos = sc.center_bohr.0;
    let d_pos = sd.center_bohr.0;

    let dim_ab = la + lb + 2;
    let n_tuv_ab = dim_ab * dim_ab * dim_ab;
    let dim_cd = lc + ld + 2;
    let n_tuv_cd = dim_cd * dim_cd * dim_cd;
    let l_tot = la + lb + lc + ld + 1;

    let mut d_a = [0.0; 3];
    let mut d_b = [0.0; 3];
    let mut d_c = [0.0; 3];

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            let p = pa.exponent + pb.exponent;
            let px = (pa.exponent * a_pos[0] + pb.exponent * b_pos[0]) / p;
            let py = (pa.exponent * a_pos[1] + pb.exponent * b_pos[1]) / p;
            let pz = (pa.exponent * a_pos[2] + pb.exponent * b_pos[2]) / p;

            let ex_ab = hermite_e_1d(la + 1, lb + 1, pa.exponent, pb.exponent, a_pos[0], b_pos[0]);
            let ey_ab = hermite_e_1d(la + 1, lb + 1, pa.exponent, pb.exponent, a_pos[1], b_pos[1]);
            let ez_ab = hermite_e_1d(la + 1, lb + 1, pa.exponent, pb.exponent, a_pos[2], b_pos[2]);
            let wab = pa.coefficient * pb.coefficient;

            // Precontract Gamma_cart * Hermite_ab into 7 arrays indexed as [k_ab][t,u,v][ic,id]
            // k_ab: 0=val, 1=dAx, 2=dAy, 3=dAz, 4=dBx, 5=dBy, 6=dBz
            let ncd_pair = ncc * ncd;
            let mut g_ab = vec![0.0; 7 * n_tuv_ab * ncd_pair];
            for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
                let na_norm = cartesian_normalization(pa.exponent, ax_u, ay_u, az_u);
                let ax = ax_u as usize;
                let ay = ay_u as usize;
                let az = az_u as usize;
                for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                    let nb_norm = cartesian_normalization(pb.exponent, bx_u, by_u, bz_u);
                    let w_norm = wab * na_norm * nb_norm;
                    let ab_off = (ia * ncb + ib) * ncd_pair;
                    let g_slice = &gamma_cart[ab_off..ab_off + ncd_pair];
                    if g_slice.iter().all(|&x| x.abs() < 1.0e-18) {
                        continue;
                    }
                    let bx = bx_u as usize;
                    let by = by_u as usize;
                    let bz = bz_u as usize;

                    for t in 0..=(ax + bx + 1) {
                        let ex0 = if t <= ax + bx {
                            ex_ab.get(ax, bx, t)
                        } else {
                            0.0
                        };
                        let dax = d_hermite_da(&ex_ab, ax, bx, t, pa.exponent);
                        let dbx = d_hermite_db(&ex_ab, ax, bx, t, pb.exponent);
                        for u in 0..=(ay + by + 1) {
                            let ey0 = if u <= ay + by {
                                ey_ab.get(ay, by, u)
                            } else {
                                0.0
                            };
                            let day = d_hermite_da(&ey_ab, ay, by, u, pa.exponent);
                            let dby = d_hermite_db(&ey_ab, ay, by, u, pb.exponent);
                            for v in 0..=(az + bz + 1) {
                                let ez0 = if v <= az + bz {
                                    ez_ab.get(az, bz, v)
                                } else {
                                    0.0
                                };
                                let daz = d_hermite_da(&ez_ab, az, bz, v, pa.exponent);
                                let dbz = d_hermite_db(&ez_ab, az, bz, v, pb.exponent);

                                let vals = [
                                    w_norm * ex0 * ey0 * ez0,
                                    w_norm * dax * ey0 * ez0,
                                    w_norm * ex0 * day * ez0,
                                    w_norm * ex0 * ey0 * daz,
                                    w_norm * dbx * ey0 * ez0,
                                    w_norm * ex0 * dby * ez0,
                                    w_norm * ex0 * ey0 * dbz,
                                ];
                                let tuv = (t * dim_ab + u) * dim_ab + v;
                                for (k_ab, &wk) in vals.iter().enumerate() {
                                    if wk.abs() < 1.0e-20 {
                                        continue;
                                    }
                                    let dst = &mut g_ab[(k_ab * n_tuv_ab + tuv) * ncd_pair
                                        ..(k_ab * n_tuv_ab + tuv + 1) * ncd_pair];
                                    for icd in 0..ncd_pair {
                                        dst[icd] += wk * g_slice[icd];
                                    }
                                }
                            }
                        }
                    }
                }
            }

            for pc in &sc.primitives {
                for pd in &sd.primitives {
                    let q = pc.exponent + pd.exponent;
                    let qx = (pc.exponent * c_pos[0] + pd.exponent * d_pos[0]) / q;
                    let qy = (pc.exponent * c_pos[1] + pd.exponent * d_pos[1]) / q;
                    let qz = (pc.exponent * c_pos[2] + pd.exponent * d_pos[2]) / q;

                    let ex_cd =
                        hermite_e_1d(lc + 1, ld, pc.exponent, pd.exponent, c_pos[0], d_pos[0]);
                    let ey_cd =
                        hermite_e_1d(lc + 1, ld, pc.exponent, pd.exponent, c_pos[1], d_pos[1]);
                    let ez_cd =
                        hermite_e_1d(lc + 1, ld, pc.exponent, pd.exponent, c_pos[2], d_pos[2]);

                    let rho = p * q / (p + q);
                    let prefactor = 2.0 * std::f64::consts::PI.powf(2.5) / (p * q * (p + q).sqrt());
                    let r_tab = match omega {
                        Some(w) => HermiteCoulombTable::compute_erf_attenuated(
                            l_tot,
                            rho,
                            [px - qx, py - qy, pz - qz],
                            w,
                        ),
                        None => {
                            HermiteCoulombTable::compute(l_tot, rho, [px - qx, py - qy, pz - qz])
                        }
                    };
                    let wcd = pc.coefficient * pd.coefficient * prefactor;

                    // Precontract g_ab[0..7] with CD factors per (ic, id)
                    let mut cd_herm = vec![0.0; 4 * n_tuv_cd];
                    for (ic, &[cx_u, cy_u, cz_u]) in tuples_c.iter().enumerate() {
                        let nc_norm = cartesian_normalization(pc.exponent, cx_u, cy_u, cz_u);
                        let cx_i = cx_u as usize;
                        let cy_i = cy_u as usize;
                        let cz_i = cz_u as usize;
                        for (id, &[dx_u, dy_u, dz_u]) in tuples_d.iter().enumerate() {
                            let nd_norm = cartesian_normalization(pd.exponent, dx_u, dy_u, dz_u);
                            let w_cd = wcd * nc_norm * nd_norm;
                            let icd = ic * ncd + id;
                            let dx_i = dx_u as usize;
                            let dy_i = dy_u as usize;
                            let dz_i = dz_u as usize;

                            // Precompute Hermite_cd[0..4][tau, nu, phi] for this (ic, id)
                            cd_herm.fill(0.0);
                            for tau in 0..=(cx_i + dx_i + 1) {
                                let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                                let e0 = if tau <= cx_i + dx_i {
                                    sign_t * ex_cd.get(cx_i, dx_i, tau)
                                } else {
                                    0.0
                                };
                                let dcx =
                                    sign_t * d_hermite_da(&ex_cd, cx_i, dx_i, tau, pc.exponent);
                                for nu in 0..=(cy_i + dy_i + 1) {
                                    let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                                    let f0 = if nu <= cy_i + dy_i {
                                        sign_u * ey_cd.get(cy_i, dy_i, nu)
                                    } else {
                                        0.0
                                    };
                                    let dcy =
                                        sign_u * d_hermite_da(&ey_cd, cy_i, dy_i, nu, pc.exponent);
                                    for phi in 0..=(cz_i + dz_i + 1) {
                                        let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                                        let g0 = if phi <= cz_i + dz_i {
                                            sign_v * ez_cd.get(cz_i, dz_i, phi)
                                        } else {
                                            0.0
                                        };
                                        let dcz = sign_v
                                            * d_hermite_da(&ez_cd, cz_i, dz_i, phi, pc.exponent);
                                        let off = (tau * dim_cd + nu) * dim_cd + phi;
                                        cd_herm[off] = w_cd * e0 * f0 * g0;
                                        cd_herm[n_tuv_cd + off] = w_cd * dcx * f0 * g0;
                                        cd_herm[2 * n_tuv_cd + off] = w_cd * e0 * dcy * g0;
                                        cd_herm[3 * n_tuv_cd + off] = w_cd * e0 * f0 * dcz;
                                    }
                                }
                            }

                            // Accumulate dA, dB (using cd_herm[0]) and dC (using cd_herm[1..4])
                            for t in 0..dim_ab {
                                for u in 0..=(la + lb + 1 - t) {
                                    for v in 0..=(la + lb + 1 - t - u) {
                                        let tuv = (t * dim_ab + u) * dim_ab + v;
                                        let g0_val = g_ab[tuv * ncd_pair + icd];
                                        let ga_x = g_ab[(n_tuv_ab + tuv) * ncd_pair + icd];
                                        let ga_y = g_ab[(2 * n_tuv_ab + tuv) * ncd_pair + icd];
                                        let ga_z = g_ab[(3 * n_tuv_ab + tuv) * ncd_pair + icd];
                                        let gb_x = g_ab[(4 * n_tuv_ab + tuv) * ncd_pair + icd];
                                        let gb_y = g_ab[(5 * n_tuv_ab + tuv) * ncd_pair + icd];
                                        let gb_z = g_ab[(6 * n_tuv_ab + tuv) * ncd_pair + icd];

                                        let mut r_c0 = 0.0;
                                        let mut r_cx = 0.0;
                                        let mut r_cy = 0.0;
                                        let mut r_cz = 0.0;
                                        let need_ab = (ga_x.abs()
                                            + ga_y.abs()
                                            + ga_z.abs()
                                            + gb_x.abs()
                                            + gb_y.abs()
                                            + gb_z.abs())
                                            > 1.0e-20;
                                        let need_c = g0_val.abs() > 1.0e-20;
                                        if !need_ab && !need_c {
                                            continue;
                                        }

                                        for tau in 0..=(cx_i + dx_i + 1) {
                                            for nu in 0..=(cy_i + dy_i + 1) {
                                                for phi in 0..=(cz_i + dz_i + 1) {
                                                    if t + u + v + tau + nu + phi > l_tot {
                                                        continue;
                                                    }
                                                    let r = r_tab.get(t + tau, u + nu, v + phi);
                                                    let off = (tau * dim_cd + nu) * dim_cd + phi;
                                                    if need_ab {
                                                        r_c0 += cd_herm[off] * r;
                                                    }
                                                    if need_c {
                                                        r_cx += cd_herm[n_tuv_cd + off] * r;
                                                        r_cy += cd_herm[2 * n_tuv_cd + off] * r;
                                                        r_cz += cd_herm[3 * n_tuv_cd + off] * r;
                                                    }
                                                }
                                            }
                                        }

                                        d_a[0] += ga_x * r_c0;
                                        d_a[1] += ga_y * r_c0;
                                        d_a[2] += ga_z * r_c0;
                                        d_b[0] += gb_x * r_c0;
                                        d_b[1] += gb_y * r_c0;
                                        d_b[2] += gb_z * r_c0;
                                        d_c[0] += g0_val * r_cx;
                                        d_c[1] += g0_val * r_cy;
                                        d_c[2] += g0_val * r_cz;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let atom_a = sa.atom_index;
    let atom_b = sb.atom_index;
    let atom_c = sc.atom_index;
    let atom_d = sd.atom_index;
    for q in 0..3 {
        let d_d = -(d_a[q] + d_b[q] + d_c[q]);
        grad[atom_a][q] += d_a[q];
        grad[atom_b][q] += d_b[q];
        grad[atom_c][q] += d_c[q];
        grad[atom_d][q] += d_d;
    }

    Ok(())
}

#[cfg(test)]
fn backtransform_quartet_to_cart(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    ao: &[f64],
) -> Result<Vec<f64>> {
    let shells = [sa, sb, sc, sd];
    let nin = [
        sa.n_functions(),
        sb.n_functions(),
        sc.n_functions(),
        sd.n_functions(),
    ];
    let needs: [bool; 4] = [
        sa.is_spherical && sa.angular_momentum.0 >= 2,
        sb.is_spherical && sb.angular_momentum.0 >= 2,
        sc.is_spherical && sc.angular_momentum.0 >= 2,
        sd.is_spherical && sd.angular_momentum.0 >= 2,
    ];
    if needs.iter().all(|&b| !b) {
        return Ok(ao.to_vec());
    }

    let mut mats: [Option<Vec<f64>>; 4] = [None, None, None, None];
    let mut ncart = nin;
    for k in 0..4 {
        if needs[k] {
            let (rows, cols, m) = cartesian_to_spherical_matrix(shells[k].angular_momentum.0)?;
            debug_assert_eq!(rows, nin[k]);
            ncart[k] = cols;
            mats[k] = Some(m);
        }
    }

    // Backtransform axis 0: M_0^T (ncart[0] x nin[0]) * ao (nin[0] x rest)
    let t0 = back_axis_0(
        ao,
        nin[0],
        ncart[0],
        nin[1] * nin[2] * nin[3],
        mats[0].as_deref(),
    );
    let t1 = back_axis_1(
        &t0,
        ncart[0],
        nin[1],
        ncart[1],
        nin[2] * nin[3],
        mats[1].as_deref(),
    );
    let t2 = back_axis_1(
        &t1,
        ncart[0] * ncart[1],
        nin[2],
        ncart[2],
        nin[3],
        mats[2].as_deref(),
    );
    let t3 = back_axis_last(
        &t2,
        ncart[0] * ncart[1] * ncart[2],
        nin[3],
        ncart[3],
        mats[3].as_deref(),
    );
    Ok(t3)
}

#[cfg(test)]
fn back_axis_0(src: &[f64], in0: usize, out0: usize, rest: usize, mat: Option<&[f64]>) -> Vec<f64> {
    let Some(m) = mat else {
        return src.to_vec();
    };
    let mut dst = vec![0.0; out0 * rest];
    for i in 0..in0 {
        for o in 0..out0 {
            let w = m[i * out0 + o];
            if w == 0.0 {
                continue;
            }
            let src_slice = &src[i * rest..(i + 1) * rest];
            let dst_slice = &mut dst[o * rest..(o + 1) * rest];
            for r in 0..rest {
                dst_slice[r] += w * src_slice[r];
            }
        }
    }
    dst
}

#[cfg(test)]
fn back_axis_1(
    src: &[f64],
    outer: usize,
    in1: usize,
    out1: usize,
    inner: usize,
    mat: Option<&[f64]>,
) -> Vec<f64> {
    let Some(m) = mat else {
        return src.to_vec();
    };
    let mut dst = vec![0.0; outer * out1 * inner];
    for a in 0..outer {
        for i in 0..in1 {
            let src_base = (a * in1 + i) * inner;
            for o in 0..out1 {
                let w = m[i * out1 + o];
                if w == 0.0 {
                    continue;
                }
                let dst_base = (a * out1 + o) * inner;
                for r in 0..inner {
                    dst[dst_base + r] += w * src[src_base + r];
                }
            }
        }
    }
    dst
}

#[cfg(test)]
fn back_axis_last(
    src: &[f64],
    outer: usize,
    in_last: usize,
    out_last: usize,
    mat: Option<&[f64]>,
) -> Vec<f64> {
    let Some(m) = mat else {
        return src.to_vec();
    };
    let mut dst = vec![0.0; outer * out_last];
    for a in 0..outer {
        let s_base = a * in_last;
        let d_base = a * out_last;
        for i in 0..in_last {
            let sval = src[s_base + i];
            if sval == 0.0 {
                continue;
            }
            for o in 0..out_last {
                dst[d_base + o] += m[i * out_last + o] * sval;
            }
        }
    }
    dst
}

#[cfg(test)]
mod step_k_2e_grad_tests {
    use super::*;
    use basis_sets::load_builtin_basis;
    use molecule_model::{Atom, Molecule};
    use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

    #[test]
    fn two_electron_gradient_new_vs_old_water_ch3_glycine() {
        let el = |z: u8| Element::from_atomic_number(z).unwrap();
        let water = Molecule {
            name: String::from("water"),
            atoms: vec![
                Atom::from_bohr(el(8), Bohr3([0.0, 0.0, 0.221669])),
                Atom::from_bohr(el(1), Bohr3([0.0, 1.430934, -0.886675])),
                Atom::from_bohr(el(1), Bohr3([0.0, -1.430934, -0.886675])),
            ],
            charge: Charge(0),
            multiplicity: SpinMultiplicity(1),
        };
        let ch3 = Molecule {
            name: String::from("ch3"),
            atoms: vec![
                Atom::from_bohr(el(6), Bohr3([0.0, 0.0, 0.0])),
                Atom::from_bohr(el(1), Bohr3([2.04, 0.0, 0.0])),
                Atom::from_bohr(el(1), Bohr3([-1.02, 1.76669, 0.0])),
                Atom::from_bohr(el(1), Bohr3([-1.02, -1.76669, 0.0])),
            ],
            charge: Charge(0),
            multiplicity: SpinMultiplicity(2),
        };
        let glycine = Molecule {
            name: String::from("glycine"),
            atoms: vec![
                Atom::from_bohr(el(7), Bohr3([-2.49, 0.42, 0.0])),
                Atom::from_bohr(el(6), Bohr3([-0.21, -0.95, 0.0])),
                Atom::from_bohr(el(6), Bohr3([2.19, 0.55, 0.0])),
                Atom::from_bohr(el(8), Bohr3([2.15, 2.86, 0.0])),
                Atom::from_bohr(el(8), Bohr3([4.26, -0.95, 0.0])),
                Atom::from_bohr(el(1), Bohr3([-4.15, -0.58, 0.0])),
                Atom::from_bohr(el(1), Bohr3([-2.51, 2.33, 0.0])),
                Atom::from_bohr(el(1), Bohr3([-0.19, -2.14, 1.67])),
                Atom::from_bohr(el(1), Bohr3([-0.19, -2.14, -1.67])),
                Atom::from_bohr(el(1), Bohr3([5.65, 0.15, 0.0])),
            ],
            charge: Charge(0),
            multiplicity: SpinMultiplicity(1),
        };

        for (label, mol, omega) in [
            ("water_conv", &water, None),
            ("ch3_uhf_conv", &ch3, None),
            ("ch3_uhf_erf", &ch3, Some(0.3)),
            ("glycine_conv", &glycine, None),
        ] {
            let basis = load_builtin_basis("6-31G(d)", mol, None).unwrap();
            let schwarz = SchwarzMatrix::compute(&basis).unwrap();
            let n = basis.n_basis();
            let mut pa = Matrix64::zeros(n, n);
            let mut pb = Matrix64::zeros(n, n);
            for i in 0..n {
                for j in 0..=i {
                    let v = 0.04 / (1.0 + ((i + j) as f64) * 0.25);
                    pa.set(i, j, v);
                    pa.set(j, i, v);
                    pb.set(i, j, v * 0.6);
                    pb.set(j, i, v * 0.6);
                }
            }
            let g_new = two_electron_gradient_contraction_impl(
                mol.atoms.len(),
                &basis,
                &schwarz,
                &pa,
                &pb,
                1.0,
                0.2,
                omega,
                None,
                1.0e-12,
            )
            .unwrap();
            let g_old = two_electron_gradient_contraction_ref(
                mol.atoms.len(),
                &basis,
                &schwarz,
                &pa,
                &pb,
                1.0,
                0.2,
                omega,
                None,
                1.0e-12,
            )
            .unwrap();
            let mut max_diff = 0.0_f64;
            for (a, b) in g_new.iter().zip(g_old.iter()) {
                for q in 0..3 {
                    max_diff = max_diff.max((a[q] - b[q]).abs());
                }
            }
            assert!(
                max_diff < 1.0e-9,
                "{label} 2e grad new vs old diff {max_diff:.3e}"
            );
        }
    }
}
