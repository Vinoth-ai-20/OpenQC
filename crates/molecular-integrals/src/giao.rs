//! One-electron Gauge-Including Atomic Orbital (GIAO / London orbital) derivative integrals
//! for shells up to $f$ ($L \le 3$) in Cartesian and spherical harmonic representations.
//!
//! # Sign and Storage Conventions
//!
//! Each London atomic orbital centered at $\mathbf{R}_\mu$ with global gauge origin $\mathbf{O}$ is:
//!
//! $$\chi_\mu(\mathbf{r}; \mathbf{B}) = \exp\!\left[-\frac{i}{2}(\mathbf{B}\times(\mathbf{R}_\mu - \mathbf{O}))\cdot\mathbf{r}\right]\phi_\mu(\mathbf{r}).$$
//!
//! For any one-electron operator $\hat{O}(\mathbf{B})$ whose first magnetic-field derivative at
//! $\mathbf{B}=0$ is purely imaginary and antisymmetric,
//!
//! $$\left.\frac{\partial O_{\mu\nu}}{\partial B_\beta}\right|_{\mathbf{B}=0} = i\,\tilde{O}_{\mu\nu}^{(\beta)},$$
//!
//! this module stores the **real antisymmetric matrix** $\tilde{O}_{\mu\nu}^{(\beta)}$:
//!
//! - Overlap derivative:
//!   $\tilde{S}_{\mu\nu}^{(\beta)} = \frac{1}{2}\langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}-\mathbf{O})]_\beta | \phi_\nu \rangle$.
//! - Nuclear attraction derivative:
//!   $\tilde{V}_{\mu\nu}^{(\beta)} = -\frac{1}{2}\sum_A Z_A \langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}-\mathbf{O})]_\beta / |\mathbf{r}-\mathbf{R}_A| | \phi_\nu \rangle$.
//! - Kinetic derivative:
//!   $\tilde{T}_{\mu\nu}^{(\beta)} = \frac{1}{2}\langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}-\mathbf{O})]_\beta (-\frac{1}{2}\nabla^2) | \phi_\nu \rangle - \frac{1}{2}\langle \phi_\mu | [(\mathbf{r}-\mathbf{R}_\nu)\times\nabla]_\beta | \phi_\nu \rangle$.
//! - Mixed nuclear-magnetic-moment / external-field diamagnetic matrix $h_{N,\alpha\beta}^{mB}$
//!   (atomic units, prior to multiplying by $\alpha^2$):
//!   $h_{N,\alpha\beta,\mu\nu}^{mB} = \frac{1}{2}\langle \phi_\mu | \frac{(\mathbf{r}-\mathbf{R}_\nu)\cdot(\mathbf{r}-\mathbf{R}_N)\delta_{\alpha\beta} - (r_\alpha - R_{N,\alpha})(r_\beta - R_{\nu,\beta})}{r_N^3} | \phi_\nu \rangle + \frac{1}{2}\langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}-\mathbf{O})]_\beta \frac{[(\mathbf{r}-\mathbf{R}_N)\times\nabla]_\alpha}{r_N^3} | \phi_\nu \rangle$.
//!
//! All formulas follow Ditchfield (1974), Wolinski, Hinton & Pulay (1990), and
//! Helgaker & Jørgensen (1991). See `docs/NMR_DESIGN.md` for full derivations.

use std::f64::consts::PI;

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use quantum_types::Result;
use rayon::prelude::*;

use crate::hermite::{HermiteCoulombTable, HermiteE1D, hermite_e_1d, hermite_e_1d_into};
use crate::spherical::cartesian_to_spherical_matrix;
use crate::two_electron::SchwarzMatrix;

/// Real antisymmetric one-electron GIAO magnetic-field derivative matrices $\tilde{S}^B, \tilde{T}^B, \tilde{V}^B$.
#[derive(Debug, Clone)]
pub struct GiaoOneElectronDerivs {
    pub gauge_origin_bohr: [f64; 3],
    /// Overlap derivatives $[\tilde{S}^{B_x}, \tilde{S}^{B_y}, \tilde{S}^{B_z}]$.
    pub overlap_b: [Matrix64; 3],
    /// Kinetic derivatives $[\tilde{T}^{B_x}, \tilde{T}^{B_y}, \tilde{T}^{B_z}]$.
    pub kinetic_b: [Matrix64; 3],
    /// Nuclear attraction derivatives $[\tilde{V}^{B_x}, \tilde{V}^{B_y}, \tilde{V}^{B_z}]$.
    pub nuclear_b: [Matrix64; 3],
}

/// Compute exact analytical one-electron GIAO derivative matrices $(\tilde{S}^B, \tilde{T}^B, \tilde{V}^B)$
/// at the specified global gauge origin `gauge_origin_bohr`.
pub fn compute_giao_one_electron_derivs(
    basis: &BasisSet,
    atom_positions_bohr: &[[f64; 3]],
    nuclear_charges: &[f64],
    gauge_origin_bohr: [f64; 3],
) -> Result<GiaoOneElectronDerivs> {
    let n = basis.n_basis();
    let n_shells = basis.shells.len();
    let mut s_b = std::array::from_fn(|_| Matrix64::zeros(n, n));
    let mut t_b = std::array::from_fn(|_| Matrix64::zeros(n, n));
    let mut v_b = std::array::from_fn(|_| Matrix64::zeros(n, n));

    for i in 0..n_shells {
        let sa = &basis.shells[i];
        let off_a = basis.shell_ao_offsets[i];
        let na = sa.n_functions();
        for j in 0..n_shells {
            let sb = &basis.shells[j];
            let off_b = basis.shell_ao_offsets[j];
            let nb = sb.n_functions();
            let (sb_blk, tb_blk, vb_blk) = shell_pair_giao_1e(
                sa,
                sb,
                atom_positions_bohr,
                nuclear_charges,
                gauge_origin_bohr,
            )?;
            for r in 0..na {
                for c in 0..nb {
                    let k = r * nb + c;
                    for beta in 0..3 {
                        s_b[beta].set(off_a + r, off_b + c, sb_blk[beta][k]);
                        t_b[beta].set(off_a + r, off_b + c, tb_blk[beta][k]);
                        v_b[beta].set(off_a + r, off_b + c, vb_blk[beta][k]);
                    }
                }
            }
        }
    }

    Ok(GiaoOneElectronDerivs {
        gauge_origin_bohr,
        overlap_b: s_b,
        kinetic_b: t_b,
        nuclear_b: v_b,
    })
}

/// Compute per-atom mixed diamagnetic GIAO matrices $h_{N,\alpha\beta}^{mB}$ (`[alpha * 3 + beta]`)
/// in atomic units (before multiplying by $\alpha^2$).
pub fn compute_giao_dia_integrals(
    basis: &BasisSet,
    atom_positions_bohr: &[[f64; 3]],
    gauge_origin_bohr: [f64; 3],
) -> Result<Vec<[Matrix64; 9]>> {
    let n = basis.n_basis();
    let n_atoms = atom_positions_bohr.len();
    let n_shells = basis.shells.len();
    let mut out: Vec<[Matrix64; 9]> = (0..n_atoms)
        .map(|_| std::array::from_fn(|_| Matrix64::zeros(n, n)))
        .collect();

    for i in 0..n_shells {
        let sa = &basis.shells[i];
        let off_a = basis.shell_ao_offsets[i];
        let na = sa.n_functions();
        for j in 0..n_shells {
            let sb = &basis.shells[j];
            let off_b = basis.shell_ao_offsets[j];
            let nb = sb.n_functions();
            let blk = shell_pair_giao_dia(sa, sb, atom_positions_bohr, gauge_origin_bohr)?;
            for a in 0..n_atoms {
                for comp in 0..9 {
                    for r in 0..na {
                        for c in 0..nb {
                            out[a][comp].set(off_a + r, off_b + c, blk[a][comp][r * nb + c]);
                        }
                    }
                }
            }
        }
    }

    Ok(out)
}

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn ket_deriv_1d_t0(e: &HermiteE1D, a: usize, b: usize, alpha_b: f64) -> f64 {
    let up = -2.0 * alpha_b * e.get(a, b + 1, 0);
    let dn = if b >= 1 {
        (b as f64) * e.get(a, b - 1, 0)
    } else {
        0.0
    };
    up + dn
}

#[inline]
fn ket_lap_1d_t0(e: &HermiteE1D, a: usize, b: usize, alpha_b: f64) -> f64 {
    let t_up = 4.0 * alpha_b * alpha_b * e.get(a, b + 2, 0);
    let t_mid = -2.0 * alpha_b * ((2 * b + 1) as f64) * e.get(a, b, 0);
    let t_dn = if b >= 2 {
        ((b * (b - 1)) as f64) * e.get(a, b - 2, 0)
    } else {
        0.0
    };
    t_up + t_mid + t_dn
}

/// 1D overlap of `<a | (x - B_x) * (d^2/dx^2) | b>` at Hermite order `t=0`.
#[inline]
fn ket_x_lap_1d_t0(e: &HermiteE1D, a: usize, b: usize, alpha_b: f64) -> f64 {
    let t_up = 4.0 * alpha_b * alpha_b * e.get(a, b + 3, 0);
    let t_mid = -2.0 * alpha_b * ((2 * b + 1) as f64) * e.get(a, b + 1, 0);
    let t_dn = if b >= 2 {
        ((b * (b - 1)) as f64) * e.get(a, b - 1, 0)
    } else {
        0.0
    };
    t_up + t_mid + t_dn
}

#[inline]
fn ket_deriv_e(e: &HermiteE1D, a: usize, b: usize, t: usize, alpha_b: f64) -> f64 {
    let up = if t <= a + b + 1 {
        -2.0 * alpha_b * e.get(a, b + 1, t)
    } else {
        0.0
    };
    let dn = if b >= 1 && t < a + b {
        (b as f64) * e.get(a, b - 1, t)
    } else {
        0.0
    };
    up + dn
}

#[allow(clippy::type_complexity)]
fn transform_pair_blocks(
    sa: &ContractedShell,
    sb: &ContractedShell,
    nca: usize,
    ncb: usize,
) -> Result<(usize, usize, Option<Vec<f64>>, Option<Vec<f64>>)> {
    let need_a = sa.is_spherical && sa.angular_momentum.0 >= 2;
    let need_b = sb.is_spherical && sb.angular_momentum.0 >= 2;
    let (na, ca) = if need_a {
        let (rows, _, m) = cartesian_to_spherical_matrix(sa.angular_momentum.0)?;
        (rows, Some(m))
    } else {
        (nca, None)
    };
    let (nb, cb) = if need_b {
        let (rows, _, m) = cartesian_to_spherical_matrix(sb.angular_momentum.0)?;
        (rows, Some(m))
    } else {
        (ncb, None)
    };
    Ok((na, nb, ca, cb))
}

fn apply_sph(
    blk: &[f64],
    nca: usize,
    ncb: usize,
    na: usize,
    nb: usize,
    ca: &Option<Vec<f64>>,
    cb: &Option<Vec<f64>>,
) -> Vec<f64> {
    if ca.is_none() && cb.is_none() {
        return blk.to_vec();
    }
    let mut out = vec![0.0; na * nb];
    for i in 0..na {
        for j in 0..nb {
            let mut acc = 0.0;
            for ia in 0..nca {
                let wa = match ca {
                    Some(m) => m[i * nca + ia],
                    None => {
                        if i == ia {
                            1.0
                        } else {
                            0.0
                        }
                    }
                };
                if wa == 0.0 {
                    continue;
                }
                for ib in 0..ncb {
                    let wb = match cb {
                        Some(m) => m[j * ncb + ib],
                        None => {
                            if j == ib {
                                1.0
                            } else {
                                0.0
                            }
                        }
                    };
                    acc += wa * wb * blk[ia * ncb + ib];
                }
            }
            out[i * nb + j] = acc;
        }
    }
    out
}

#[allow(clippy::type_complexity)]
fn shell_pair_giao_1e(
    sa: &ContractedShell,
    sb: &ContractedShell,
    atom_positions: &[[f64; 3]],
    nuclear_charges: &[f64],
    gauge_o: [f64; 3],
) -> Result<([Vec<f64>; 3], [Vec<f64>; 3], [Vec<f64>; 3])> {
    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let nca = tuples_a.len();
    let ncb = tuples_b.len();
    let n_pair = nca * ncb;

    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let rab = [
        a_pos[0] - b_pos[0],
        a_pos[1] - b_pos[1],
        a_pos[2] - b_pos[2],
    ];
    let bo = [
        b_pos[0] - gauge_o[0],
        b_pos[1] - gauge_o[1],
        b_pos[2] - gauge_o[2],
    ];
    let has_rab = rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2] > 1.0e-30;

    let mut sb_cart = [vec![0.0; n_pair], vec![0.0; n_pair], vec![0.0; n_pair]];
    let mut tb_cart = [vec![0.0; n_pair], vec![0.0; n_pair], vec![0.0; n_pair]];
    let mut vb_cart = [vec![0.0; n_pair], vec![0.0; n_pair], vec![0.0; n_pair]];

    let l_tot_max = la + lb + 1;

    for pa in &sa.primitives {
        let alpha_a = pa.exponent;
        for pb in &sb.primitives {
            let alpha_b = pb.exponent;
            let p = alpha_a + alpha_b;
            let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
            let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
            let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

            // Need lb + 3 for <(x - B_x) d^2/dx^2>
            let ex = hermite_e_1d(la, lb + 3, alpha_a, alpha_b, a_pos[0], b_pos[0]);
            let ey = hermite_e_1d(la, lb + 3, alpha_a, alpha_b, a_pos[1], b_pos[1]);
            let ez = hermite_e_1d(la, lb + 3, alpha_a, alpha_b, a_pos[2], b_pos[2]);

            let pref_ovlp = (PI / p).powf(1.5);
            let pref_coul = 2.0 * PI / p;

            let r_tables: Vec<HermiteCoulombTable> = if has_rab {
                atom_positions
                    .iter()
                    .map(|c| {
                        HermiteCoulombTable::compute(
                            l_tot_max,
                            p,
                            [px - c[0], py - c[1], pz - c[2]],
                        )
                    })
                    .collect()
            } else {
                Vec::new()
            };

            for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
                let norm_a = cartesian_normalization(alpha_a, ax_u, ay_u, az_u);
                let (ax, ay, az) = (ax_u as usize, ay_u as usize, az_u as usize);
                for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                    let norm_b = cartesian_normalization(alpha_b, bx_u, by_u, bz_u);
                    let w = pa.coefficient * pb.coefficient * norm_a * norm_b;
                    let (bx, by, bz) = (bx_u as usize, by_u as usize, bz_u as usize);
                    let k = ia * ncb + ib;

                    let sx = ex.get(ax, bx, 0);
                    let sy = ey.get(ay, by, 0);
                    let sz = ez.get(az, bz, 0);

                    // <a | r_k - B_k | b> in 1D
                    let rbx = ex.get(ax, bx + 1, 0);
                    let rby = ey.get(ay, by + 1, 0);
                    let rbz = ez.get(az, bz + 1, 0);

                    // <a | d/dr_k | b> in 1D
                    let dx = ket_deriv_1d_t0(&ex, ax, bx, alpha_b);
                    let dy = ket_deriv_1d_t0(&ey, ay, by, alpha_b);
                    let dz = ket_deriv_1d_t0(&ez, az, bz, alpha_b);

                    let w_ovlp = w * pref_ovlp;

                    // Orbital angular momentum term relative to B: -0.5 * <(r - B) x grad>
                    let l_b = [
                        sx * (rby * dz - rbz * dy),
                        sy * (rbz * dx - rbx * dz),
                        sz * (rbx * dy - rby * dx),
                    ];
                    for beta in 0..3 {
                        tb_cart[beta][k] -= 0.5 * w_ovlp * l_b[beta];
                    }

                    if !has_rab {
                        continue;
                    }

                    // <a | r_k - O_k | b> = <(r_k - B_k)> + (B_k - O_k) * s_k
                    let r_vec_ovlp = [
                        (rbx + bo[0] * sx) * sy * sz,
                        sx * (rby + bo[1] * sy) * sz,
                        sx * sy * (rbz + bo[2] * sz),
                    ];
                    let s_b_val = cross(rab, r_vec_ovlp);
                    for beta in 0..3 {
                        sb_cart[beta][k] += 0.5 * w_ovlp * s_b_val[beta];
                    }

                    // GIAO phase kinetic term: 0.5 * [R_AB x <(r - O)(-0.5 * nabla^2)>]
                    let lx = ket_lap_1d_t0(&ex, ax, bx, alpha_b);
                    let ly = ket_lap_1d_t0(&ey, ay, by, alpha_b);
                    let lz = ket_lap_1d_t0(&ez, az, bz, alpha_b);
                    let xlx = ket_x_lap_1d_t0(&ex, ax, bx, alpha_b) + bo[0] * lx;
                    let yly = ket_x_lap_1d_t0(&ey, ay, by, alpha_b) + bo[1] * ly;
                    let zlz = ket_x_lap_1d_t0(&ez, az, bz, alpha_b) + bo[2] * lz;
                    let r_t_vec = [
                        -0.5 * (xlx * sy * sz + (rbx + bo[0] * sx) * (ly * sz + sy * lz)),
                        -0.5 * (sx * yly * sz + (rby + bo[1] * sy) * (lx * sz + sx * lz)),
                        -0.5 * (sx * sy * zlz + (rbz + bo[2] * sz) * (lx * sy + sx * ly)),
                    ];
                    let t_phase = cross(rab, r_t_vec);
                    for beta in 0..3 {
                        tb_cart[beta][k] += 0.5 * w_ovlp * t_phase[beta];
                    }

                    // Nuclear attraction derivative: -0.5 * sum_A Z_A [R_AB x <(r - O)/r_A>]
                    let w_coul = w * pref_coul;
                    let mut r_v_vec = [0.0_f64; 3];
                    for (r_tab, &z_a) in r_tables.iter().zip(nuclear_charges.iter()) {
                        let mut vx = 0.0;
                        let mut vy = 0.0;
                        let mut vz = 0.0;
                        for t in 0..=(ax + bx + 1) {
                            let ex0 = if t <= ax + bx { ex.get(ax, bx, t) } else { 0.0 };
                            let ex_r = ex.get(ax, bx + 1, t) + bo[0] * ex0;
                            for u in 0..=(ay + by + 1) {
                                let ey0 = if u <= ay + by { ey.get(ay, by, u) } else { 0.0 };
                                let ey_r = ey.get(ay, by + 1, u) + bo[1] * ey0;
                                for v in 0..=(az + bz + 1) {
                                    let ez0 = if v <= az + bz { ez.get(az, bz, v) } else { 0.0 };
                                    let ez_r = ez.get(az, bz + 1, v) + bo[2] * ez0;
                                    let r_tuv = r_tab.get(t, u, v);
                                    vx += ex_r * ey0 * ez0 * r_tuv;
                                    vy += ex0 * ey_r * ez0 * r_tuv;
                                    vz += ex0 * ey0 * ez_r * r_tuv;
                                }
                            }
                        }
                        r_v_vec[0] -= z_a * vx;
                        r_v_vec[1] -= z_a * vy;
                        r_v_vec[2] -= z_a * vz;
                    }
                    let v_phase = cross(rab, r_v_vec);
                    for beta in 0..3 {
                        vb_cart[beta][k] += 0.5 * w_coul * v_phase[beta];
                    }
                }
            }
        }
    }

    let (na, nb, ca, cb) = transform_pair_blocks(sa, sb, nca, ncb)?;
    Ok((
        std::array::from_fn(|b| apply_sph(&sb_cart[b], nca, ncb, na, nb, &ca, &cb)),
        std::array::from_fn(|b| apply_sph(&tb_cart[b], nca, ncb, na, nb, &ca, &cb)),
        std::array::from_fn(|b| apply_sph(&vb_cart[b], nca, ncb, na, nb, &ca, &cb)),
    ))
}

fn shell_pair_giao_dia(
    sa: &ContractedShell,
    sb: &ContractedShell,
    atom_positions: &[[f64; 3]],
    gauge_o: [f64; 3],
) -> Result<Vec<[Vec<f64>; 9]>> {
    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let nca = tuples_a.len();
    let ncb = tuples_b.len();
    let n_pair = nca * ncb;
    let n_atoms = atom_positions.len();

    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let rab = [
        a_pos[0] - b_pos[0],
        a_pos[1] - b_pos[1],
        a_pos[2] - b_pos[2],
    ];
    let bo = [
        b_pos[0] - gauge_o[0],
        b_pos[1] - gauge_o[1],
        b_pos[2] - gauge_o[2],
    ];
    let has_rab = rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2] > 1.0e-30;

    let mut dia_cart: Vec<[Vec<f64>; 9]> = (0..n_atoms)
        .map(|_| std::array::from_fn(|_| vec![0.0; n_pair]))
        .collect();

    // Extra +1 for (r - O) and +1 for d/dr on ket, plus +1 for R_{t+1,u,v}
    let l_tot_max = la + lb + 3;

    for pa in &sa.primitives {
        let alpha_a = pa.exponent;
        for pb in &sb.primitives {
            let alpha_b = pb.exponent;
            let p = alpha_a + alpha_b;
            let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
            let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
            let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

            let ex = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[0], b_pos[0]);
            let ey = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[1], b_pos[1]);
            let ez = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[2], b_pos[2]);

            let pref_coul = 2.0 * PI / p;
            let r_tables: Vec<HermiteCoulombTable> = atom_positions
                .iter()
                .map(|c| {
                    HermiteCoulombTable::compute(l_tot_max, p, [px - c[0], py - c[1], pz - c[2]])
                })
                .collect();

            for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
                let norm_a = cartesian_normalization(alpha_a, ax_u, ay_u, az_u);
                let (ax, ay, az) = (ax_u as usize, ay_u as usize, az_u as usize);
                for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                    let norm_b = cartesian_normalization(alpha_b, bx_u, by_u, bz_u);
                    let w_coul = pa.coefficient * pb.coefficient * norm_a * norm_b * pref_coul;
                    let (bx, by, bz) = (bx_u as usize, by_u as usize, bz_u as usize);
                    let k = ia * ncb + ib;

                    let tx_max = ax + bx + 2;
                    let uy_max = ay + by + 2;
                    let vz_max = az + bz + 2;

                    for (atom_idx, r_tab) in r_tables.iter().enumerate() {
                        // Term 1: 0.5 * <(r-B).(r-C) delta_{ab} - (r_a-C_a)(r_b-B_b)>/r_C^3
                        let mut d_tens = [0.0_f64; 9];
                        // Term 2: 0.5 * [R_AB x <(r-O) [(r-C) x grad]_a / r_C^3>]_b
                        let mut k_mat = [[0.0_f64; 3]; 3]; // k_mat[gamma][alpha]

                        for t in 0..=tx_max {
                            let ex0 = if t <= ax + bx { ex.get(ax, bx, t) } else { 0.0 };
                            let ex_rb = if t <= ax + bx + 1 {
                                ex.get(ax, bx + 1, t)
                            } else {
                                0.0
                            };
                            let ex_ro = ex_rb + bo[0] * ex0;
                            let ex_d = if t <= ax + bx + 1 {
                                ket_deriv_e(&ex, ax, bx, t, alpha_b)
                            } else {
                                0.0
                            };
                            let ex_r_times_d = if t <= ax + bx + 2 {
                                ket_deriv_e(&ex, ax, bx + 1, t, alpha_b) + bo[0] * ex_d - ex0
                            } else {
                                0.0
                            };

                            for u in 0..=uy_max {
                                let ey0 = if u <= ay + by { ey.get(ay, by, u) } else { 0.0 };
                                let ey_rb = if u <= ay + by + 1 {
                                    ey.get(ay, by + 1, u)
                                } else {
                                    0.0
                                };
                                let ey_ro = ey_rb + bo[1] * ey0;
                                let ey_d = if u <= ay + by + 1 {
                                    ket_deriv_e(&ey, ay, by, u, alpha_b)
                                } else {
                                    0.0
                                };
                                let ey_r_times_d = if u <= ay + by + 2 {
                                    ket_deriv_e(&ey, ay, by + 1, u, alpha_b) + bo[1] * ey_d - ey0
                                } else {
                                    0.0
                                };

                                for v in 0..=vz_max {
                                    let ez0 = if v <= az + bz { ez.get(az, bz, v) } else { 0.0 };
                                    let ez_rb = if v <= az + bz + 1 {
                                        ez.get(az, bz + 1, v)
                                    } else {
                                        0.0
                                    };
                                    let ez_ro = ez_rb + bo[2] * ez0;
                                    let ez_d = if v <= az + bz + 1 {
                                        ket_deriv_e(&ez, az, bz, v, alpha_b)
                                    } else {
                                        0.0
                                    };
                                    let ez_r_times_d = if v <= az + bz + 2 {
                                        ket_deriv_e(&ez, az, bz + 1, v, alpha_b) + bo[2] * ez_d
                                            - ez0
                                    } else {
                                        0.0
                                    };

                                    let rx_c = -r_tab.get(t + 1, u, v);
                                    let ry_c = -r_tab.get(t, u + 1, v);
                                    let rz_c = -r_tab.get(t, u, v + 1);
                                    let r_c = [rx_c, ry_c, rz_c];

                                    // Term 1 (only needs t<=ax+bx+1 etc., extra terms vanish since ex0=ex_rb=0)
                                    let b_vec =
                                        [ex_rb * ey0 * ez0, ex0 * ey_rb * ez0, ex0 * ey0 * ez_rb];
                                    for a_ax in 0..3 {
                                        for b_ax in 0..3 {
                                            d_tens[a_ax * 3 + b_ax] += b_vec[a_ax] * r_c[b_ax];
                                        }
                                    }

                                    if !has_rab {
                                        continue;
                                    }

                                    // Term 2: K[gamma][alpha] = <(r_gamma - O_gamma) * [(r - C) x grad]_alpha / r_C^3>
                                    // alpha = 0: ry_c * dz - rz_c * dy
                                    k_mat[0][0] += ex_ro * (ry_c * ey0 * ez_d - rz_c * ey_d * ez0);
                                    k_mat[1][0] +=
                                        ex0 * (ry_c * ey_ro * ez_d - rz_c * ey_r_times_d * ez0);
                                    k_mat[2][0] +=
                                        ex0 * (ry_c * ey0 * ez_r_times_d - rz_c * ey_d * ez_ro);
                                    // alpha = 1: rz_c * dx - rx_c * dz
                                    k_mat[0][1] +=
                                        ey0 * (rz_c * ex_r_times_d * ez0 - rx_c * ex_ro * ez_d);
                                    k_mat[1][1] += ey_ro * (rz_c * ex_d * ez0 - rx_c * ex0 * ez_d);
                                    k_mat[2][1] +=
                                        ey0 * (rz_c * ex_d * ez_ro - rx_c * ex0 * ez_r_times_d);
                                    // alpha = 2: rx_c * dy - ry_c * dx
                                    k_mat[0][2] +=
                                        ez0 * (rx_c * ex_ro * ey_d - ry_c * ex_r_times_d * ey0);
                                    k_mat[1][2] +=
                                        ez0 * (rx_c * ex0 * ey_r_times_d - ry_c * ex_d * ey_ro);
                                    k_mat[2][2] += ez_ro * (rx_c * ex0 * ey_d - ry_c * ex_d * ey0);
                                }
                            }
                        }

                        let tr = d_tens[0] + d_tens[4] + d_tens[8];
                        for a_ax in 0..3 {
                            for b_ax in 0..3 {
                                let delta = if a_ax == b_ax { tr } else { 0.0 };
                                let mut val = 0.5 * (delta - d_tens[b_ax * 3 + a_ax]);
                                if has_rab {
                                    let col_a = [k_mat[0][a_ax], k_mat[1][a_ax], k_mat[2][a_ax]];
                                    let ph = cross(rab, col_a);
                                    val += 0.5 * ph[b_ax];
                                }
                                dia_cart[atom_idx][a_ax * 3 + b_ax][k] += w_coul * val;
                            }
                        }
                    }
                }
            }
        }
    }

    let (na, nb, ca, cb) = transform_pair_blocks(sa, sb, nca, ncb)?;
    Ok(dia_cart
        .iter()
        .map(|arr| std::array::from_fn(|c| apply_sph(&arr[c], nca, ncb, na, nb, &ca, &cb)))
        .collect())
}

/// Compute the two-electron GIAO skeleton Fock derivative matrix $\tilde{G}^B[P]$
/// (real antisymmetric, storing $\mathrm{Im}(\partial G/\partial B|_0)$) via a direct,
/// Schwarz-screened, `rayon`-parallelized contraction over shell quartets.
///
/// For closed-shell HF use `exchange_scale = 1.0`:
///
/// $$\tilde{G}_{\mu\nu}^{(\beta)}[P] = \tilde{J}_{\mu\nu}^{(\beta)}[P] - \frac{c_x}{2}\left(A_{\mu\nu}^{(\beta)} - A_{\nu\mu}^{(\beta)}\right)$$
///
/// where
///
/// $$\tilde{J}_{\mu\nu}^{(\beta)}[P] = \frac{1}{2}\sum_{\lambda\sigma} P_{\lambda\sigma}\,[(\mathbf{R}_\mu - \mathbf{R}_\nu)\times \mathbf{M}^{(1)}_{\mu\nu\lambda\sigma}]_\beta,$$
/// $$A_{\mu\nu}^{(\beta)} = \frac{1}{2}\sum_{\lambda\sigma} P_{\lambda\sigma}\,[(\mathbf{R}_\mu - \mathbf{R}_\lambda)\times \mathbf{M}^{(1)}_{\mu\lambda\nu\sigma}]_\beta,$$
///
/// and $\mathbf{M}^{(1)}_{\mu\nu\lambda\sigma} = \langle \phi_\mu\phi_\lambda | (\mathbf{r}_1 - \mathbf{O})/r_{12} | \phi_\nu\phi_\sigma \rangle$.
/// Pair 1 carries the London phase $\frac{1}{2}(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}_1 - \mathbf{O})$.
/// For a real symmetric density $P_{\lambda\sigma}$, the pair-2 Coulomb term vanishes identically.
pub fn compute_giao_fock_deriv_exchange(
    basis: &BasisSet,
    density_row_major: &[f64],
    gauge_origin_bohr: [f64; 3],
    threshold: f64,
    exchange_scale: f64,
) -> Result<[Matrix64; 3]> {
    let n = basis.n_basis();
    if density_row_major.len() != n * n {
        return Err(quantum_types::EngineError::LinearAlgebra(format!(
            "GIAO G^B[P] expected {} density elements, got {}",
            n * n,
            density_row_major.len()
        )));
    }
    let ns = basis.shells.len();
    let schwarz = SchwarzMatrix::compute(basis)?;

    // Collect distinct-center unique bra shell pairs (si > sj) using exact 4-fold symmetry:
    // W(j,i|k,l) = -W(i,j|k,l) and W(i,j|l,k) = +W(i,j|k,l).
    let mut bra_pairs = Vec::new();
    for (i, si) in basis.shells.iter().enumerate() {
        let ra = si.center_bohr.0;
        for (j, sj) in basis.shells.iter().enumerate().take(i) {
            let rb = sj.center_bohr.0;
            let dx = ra[0] - rb[0];
            let dy = ra[1] - rb[1];
            let dz = ra[2] - rb[2];
            if dx * dx + dy * dy + dz * dz > 1.0e-30 {
                bra_pairs.push((i, j));
            }
        }
    }

    // Per-shell density max for conservative Schwarz screening
    let mut p_shell_max = vec![0.0_f64; ns * ns];
    for si in 0..ns {
        let oi = basis.shell_ao_offsets[si];
        let ni = basis.shells[si].n_functions();
        for sj in 0..ns {
            let oj = basis.shell_ao_offsets[sj];
            let nj = basis.shells[sj].n_functions();
            let mut m = 0.0_f64;
            for a in 0..ni {
                for b in 0..nj {
                    m = m.max(density_row_major[(oi + a) * n + (oj + b)].abs());
                }
            }
            p_shell_max[si * ns + sj] = m;
        }
    }

    // Precompute spherical transform matrices per shell
    let sph_xforms: Vec<Option<(usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                let (rows, _, m) = cartesian_to_spherical_matrix(s.angular_momentum.0)?;
                Ok(Some((rows, m)))
            } else {
                Ok(None)
            }
        })
        .collect::<Result<Vec<_>>>()?;

    // Precompute bra and ket shell-pair Hermite tables ONCE (zero per-quartet Hermite allocations!)
    let tuples_by_l: Vec<Vec<[u8; 3]>> = (0..=8u8).map(cartesian_tuples).collect();
    let max_l = basis
        .shells
        .iter()
        .map(|s| s.angular_momentum.0 as usize)
        .max()
        .unwrap_or(0);
    let _ = max_l;

    let ket_idx_pairs: Vec<(usize, usize)> = (0..ns)
        .flat_map(|sk| (0..=sk).map(move |sl| (sk, sl)))
        .collect();
    let ket_pairs: Vec<GiaoKetPair> = ket_idx_pairs
        .into_par_iter()
        .map(|(sk, sl)| GiaoKetPair::build(&basis.shells[sk], &basis.shells[sl], &tuples_by_l))
        .collect();

    let bra_data: Vec<GiaoBraPair> = bra_pairs
        .par_iter()
        .map(|&(si, sj)| {
            GiaoBraPair::build(
                &basis.shells[si],
                &basis.shells[sj],
                gauge_origin_bohr,
                &tuples_by_l,
            )
        })
        .collect();

    let n2 = n * n;
    let prim_tol = (threshold * 1.0e-5).min(1.0e-17);
    let accum = bra_pairs
        .iter()
        .zip(bra_data.iter())
        .collect::<Vec<_>>()
        .into_par_iter()
        .try_fold(
            || {
                (
                    vec![0.0_f64; 3 * n2],
                    vec![0.0_f64; 3 * n2],
                    GiaoScratch::default(),
                )
            },
            |(mut j_acc, mut a_acc, mut scratch), (&(si, sj), bra)| -> Result<_> {
                let oi = basis.shell_ao_offsets[si];
                let oj = basis.shell_ao_offsets[sj];
                let ni = basis.shells[si].n_functions();
                let nj = basis.shells[sj].n_functions();
                let q_ij = schwarz.get(si, sj);
                let rab = bra.rab;
                let rab_norm = (rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2]).sqrt();

                for sk in 0..ns {
                    let ok = basis.shell_ao_offsets[sk];
                    let nk = basis.shells[sk].n_functions();
                    let ket_row = sk * (sk + 1) / 2;
                    for sl in 0..=sk {
                        let ol = basis.shell_ao_offsets[sl];
                        let nl = basis.shells[sl].n_functions();
                        let q_kl = schwarz.get(sk, sl);
                        let p_max = p_shell_max[sk * ns + sl]
                            .max(p_shell_max[sj * ns + sl])
                            .max(p_shell_max[si * ns + sl])
                            .max(p_shell_max[sj * ns + sk])
                            .max(p_shell_max[si * ns + sk]);
                        // Conservative bound keeping significant moment-ERI contributions
                        if q_ij * q_kl * p_max * rab_norm < threshold * 1.0e-3 {
                            continue;
                        }
                        let ket = &ket_pairs[ket_row + sl];
                        let w_blk = shell_quartet_giao_w_fast(
                            bra,
                            ket,
                            prim_tol,
                            &sph_xforms[si],
                            &sph_xforms[sj],
                            &sph_xforms[sk],
                            &sph_xforms[sl],
                            &mut scratch,
                        )?;
                        let stride_c = nl;
                        let stride_b = nk * nl;
                        let stride_a = nj * nk * nl;
                        let diff_kl = sk != sl;
                        let j_fac = if diff_kl { 2.0 } else { 1.0 };
                        for a in 0..ni {
                            let mu = oi + a;
                            for b in 0..nj {
                                let nu = oj + b;
                                for c in 0..nk {
                                    let lam = ok + c;
                                    for d in 0..nl {
                                        let sig = ol + d;
                                        let idx = a * stride_a + b * stride_b + c * stride_c + d;
                                        let p_ls = density_row_major[lam * n + sig];
                                        let p_ns = density_row_major[nu * n + sig];
                                        let p_ms = density_row_major[mu * n + sig];
                                        let p_nl = density_row_major[nu * n + lam];
                                        let p_ml = density_row_major[mu * n + lam];
                                        let p_j = j_fac * p_ls;
                                        for (beta, w_b) in w_blk.iter().enumerate() {
                                            let w = w_b[idx];
                                            let base = beta * n2;
                                            let j_val = p_j * w;
                                            j_acc[base + mu * n + nu] += j_val;
                                            j_acc[base + nu * n + mu] -= j_val;
                                            a_acc[base + mu * n + lam] += p_ns * w;
                                            a_acc[base + nu * n + lam] -= p_ms * w;
                                            if diff_kl {
                                                a_acc[base + mu * n + sig] += p_nl * w;
                                                a_acc[base + nu * n + sig] -= p_ml * w;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                Ok((j_acc, a_acc, scratch))
            },
        )
        .try_reduce(
            || {
                (
                    vec![0.0_f64; 3 * n2],
                    vec![0.0_f64; 3 * n2],
                    GiaoScratch::default(),
                )
            },
            |(mut j1, mut a1, s1), (j2, a2, _)| {
                for k in 0..(3 * n2) {
                    j1[k] += j2[k];
                    a1[k] += a2[k];
                }
                Ok((j1, a1, s1))
            },
        )?;

    let (j_tot, a_tot, _) = accum;
    let mut out = std::array::from_fn(|_| Matrix64::zeros(n, n));
    for (beta, out_b) in out.iter_mut().enumerate() {
        let base = beta * n2;
        for mu in 0..n {
            for nu in 0..n {
                let j_val = j_tot[base + mu * n + nu];
                let k_val = a_tot[base + mu * n + nu] - a_tot[base + nu * n + mu];
                out_b.set(mu, nu, j_val - 0.5 * exchange_scale * k_val);
            }
        }
    }
    Ok(out)
}

#[derive(Default)]
struct GiaoScratch {
    r_scratch: crate::hermite::HermiteRScratch,
    cd_r: Vec<f64>,
    mx: Vec<f64>,
    my: Vec<f64>,
    mz: Vec<f64>,
    w_cart: [Vec<f64>; 3],
    w_out: [Vec<f64>; 3],
    sph_a: Vec<f64>,
    sph_b: Vec<f64>,
}

struct GiaoBraPrim {
    p: f64,
    inv_p: f64,
    px: f64,
    py: f64,
    pz: f64,
    bound: f64,
    ex: Vec<f64>,
    ey: Vec<f64>,
    ez: Vec<f64>,
    norms: Vec<f64>,
}

struct GiaoBraPair {
    la: usize,
    lb: usize,
    nca: usize,
    ncb: usize,
    j_dim: usize,
    t_dim: usize,
    rab: [f64; 3],
    bo: [f64; 3],
    tuples_a: Vec<[u8; 3]>,
    tuples_b: Vec<[u8; 3]>,
    prims: Vec<GiaoBraPrim>,
}

impl GiaoBraPair {
    fn build(
        sa: &ContractedShell,
        sb: &ContractedShell,
        gauge_o: [f64; 3],
        tuples_by_l: &[Vec<[u8; 3]>],
    ) -> Self {
        let la = sa.angular_momentum.0 as usize;
        let lb = sb.angular_momentum.0 as usize;
        let tuples_a = tuples_by_l[la].clone();
        let tuples_b = tuples_by_l[lb].clone();
        let nca = tuples_a.len();
        let ncb = tuples_b.len();
        let ra = sa.center_bohr.0;
        let rb = sb.center_bohr.0;
        let rab = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
        let bo = [rb[0] - gauge_o[0], rb[1] - gauge_o[1], rb[2] - gauge_o[2]];
        let j_dim = lb + 2;
        let t_dim = la + lb + 2;
        let mut prims = Vec::with_capacity(sa.primitives.len() * sb.primitives.len());
        let ab2 = rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2];
        for pa in &sa.primitives {
            let aa = pa.exponent;
            for pb in &sb.primitives {
                let ab = pb.exponent;
                let p = aa + ab;
                let mu = aa * ab / p;
                let e_ab = (-mu * ab2).exp();
                let mut ex = Vec::new();
                let mut ey = Vec::new();
                let mut ez = Vec::new();
                hermite_e_1d_into(la, lb + 1, aa, ab, ra[0], rb[0], &mut ex);
                hermite_e_1d_into(la, lb + 1, aa, ab, ra[1], rb[1], &mut ey);
                hermite_e_1d_into(la, lb + 1, aa, ab, ra[2], rb[2], &mut ez);
                let mut norms = Vec::with_capacity(nca * ncb);
                let mut max_n = 0.0_f64;
                let cp = pa.coefficient * pb.coefficient;
                for &[ax, ay, az] in &tuples_a {
                    let na = cartesian_normalization(aa, ax, ay, az);
                    for &[bx, by, bz] in &tuples_b {
                        let nb = cartesian_normalization(ab, bx, by, bz);
                        let w = cp * na * nb;
                        max_n = max_n.max(w.abs());
                        norms.push(w);
                    }
                }
                let bo_norm = (bo[0] * bo[0] + bo[1] * bo[1] + bo[2] * bo[2]).sqrt();
                let bound = max_n * e_ab * (1.0 + bo_norm + (1.0 / p).sqrt());
                prims.push(GiaoBraPrim {
                    p,
                    inv_p: 1.0 / p,
                    px: (aa * ra[0] + ab * rb[0]) / p,
                    py: (aa * ra[1] + ab * rb[1]) / p,
                    pz: (aa * ra[2] + ab * rb[2]) / p,
                    bound,
                    ex,
                    ey,
                    ez,
                    norms,
                });
            }
        }
        Self {
            la,
            lb,
            nca,
            ncb,
            j_dim,
            t_dim,
            rab,
            bo,
            tuples_a,
            tuples_b,
            prims,
        }
    }
}

struct GiaoKetPrim {
    q: f64,
    inv_q: f64,
    qx: f64,
    qy: f64,
    qz: f64,
    bound: f64,
    ex: Vec<f64>,
    ey: Vec<f64>,
    ez: Vec<f64>,
    norms: Vec<f64>,
}

struct GiaoKetPair {
    lc: usize,
    ld: usize,
    ncc: usize,
    ncd: usize,
    j_dim: usize,
    t_dim: usize,
    tuples_c: Vec<[u8; 3]>,
    tuples_d: Vec<[u8; 3]>,
    prims: Vec<GiaoKetPrim>,
}

impl GiaoKetPair {
    fn build(sc: &ContractedShell, sd: &ContractedShell, tuples_by_l: &[Vec<[u8; 3]>]) -> Self {
        let lc = sc.angular_momentum.0 as usize;
        let ld = sd.angular_momentum.0 as usize;
        let tuples_c = tuples_by_l[lc].clone();
        let tuples_d = tuples_by_l[ld].clone();
        let ncc = tuples_c.len();
        let ncd = tuples_d.len();
        let rc = sc.center_bohr.0;
        let rd = sd.center_bohr.0;
        let cd2 = (rc[0] - rd[0]).powi(2) + (rc[1] - rd[1]).powi(2) + (rc[2] - rd[2]).powi(2);
        let j_dim = ld + 1;
        let t_dim = lc + ld + 1;
        let mut prims = Vec::with_capacity(sc.primitives.len() * sd.primitives.len());
        for pc in &sc.primitives {
            let ac = pc.exponent;
            for pd in &sd.primitives {
                let ad = pd.exponent;
                let q = ac + ad;
                let mu = ac * ad / q;
                let e_cd = (-mu * cd2).exp();
                let mut ex = Vec::new();
                let mut ey = Vec::new();
                let mut ez = Vec::new();
                hermite_e_1d_into(lc, ld, ac, ad, rc[0], rd[0], &mut ex);
                hermite_e_1d_into(lc, ld, ac, ad, rc[1], rd[1], &mut ey);
                hermite_e_1d_into(lc, ld, ac, ad, rc[2], rd[2], &mut ez);
                let mut norms = Vec::with_capacity(ncc * ncd);
                let mut max_n = 0.0_f64;
                let cp = pc.coefficient * pd.coefficient;
                for &[cx, cy, cz] in &tuples_c {
                    let nc = cartesian_normalization(ac, cx, cy, cz);
                    for &[dx, dy, dz] in &tuples_d {
                        let nd = cartesian_normalization(ad, dx, dy, dz);
                        let w = cp * nc * nd;
                        max_n = max_n.max(w.abs());
                        norms.push(w);
                    }
                }
                prims.push(GiaoKetPrim {
                    q,
                    inv_q: 1.0 / q,
                    qx: (ac * rc[0] + ad * rd[0]) / q,
                    qy: (ac * rc[1] + ad * rd[1]) / q,
                    qz: (ac * rc[2] + ad * rd[2]) / q,
                    bound: max_n * e_cd,
                    ex,
                    ey,
                    ez,
                    norms,
                });
            }
        }
        Self {
            lc,
            ld,
            ncc,
            ncd,
            j_dim,
            t_dim,
            tuples_c,
            tuples_d,
            prims,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn shell_quartet_giao_w_fast<'a>(
    bra: &GiaoBraPair,
    ket: &GiaoKetPair,
    prim_tol: f64,
    xf_a: &Option<(usize, Vec<f64>)>,
    xf_b: &Option<(usize, Vec<f64>)>,
    xf_c: &Option<(usize, Vec<f64>)>,
    xf_d: &Option<(usize, Vec<f64>)>,
    sc: &'a mut GiaoScratch,
) -> Result<&'a [Vec<f64>; 3]> {
    let l_ab_1 = bra.la + bra.lb + 1;
    let l_tot_max = l_ab_1 + ket.lc + ket.ld;
    let (nca, ncb, ncc, ncd) = (bra.nca, bra.ncb, ket.ncc, ket.ncd);
    let n_cart = nca * ncb * ncc * ncd;
    let n_cd = ncc * ncd;
    let dim_ab = l_ab_1 + 1;
    let n_tuv = dim_ab * dim_ab * dim_ab;
    let cd_len = n_cd * n_tuv;
    let two_pi_52 = 2.0 * PI.powf(2.5);

    sc.mx.clear();
    sc.mx.resize(n_cart, 0.0);
    sc.my.clear();
    sc.my.resize(n_cart, 0.0);
    sc.mz.clear();
    sc.mz.resize(n_cart, 0.0);
    if sc.cd_r.len() < cd_len {
        sc.cd_r.resize(cd_len, 0.0);
    }

    let jab = bra.j_dim;
    let tab = bra.t_dim;
    let jcd = ket.j_dim;
    let tcd = ket.t_dim;
    let bo = bra.bo;
    let stride_c = ncd;
    let stride_b = ncc * ncd;
    let stride_a = ncb * ncc * ncd;

    for ab in &bra.prims {
        for cd in &ket.prims {
            let pq = ab.p + cd.q;
            let pref = two_pi_52 * ab.inv_p * cd.inv_q / pq.sqrt();
            if ab.bound * cd.bound * pref < prim_tol {
                continue;
            }
            let alpha_pq = ab.p * cd.q / pq;
            let r_dim = crate::hermite::HermiteCoulombTable::compute_into(
                l_tot_max,
                alpha_pq,
                [ab.px - cd.qx, ab.py - cd.qy, ab.pz - cd.qz],
                &mut sc.r_scratch,
            );
            let r_data = &sc.r_scratch.r0;

            sc.cd_r[..cd_len].fill(0.0);
            for (ic, &[cx_u, cy_u, cz_u]) in ket.tuples_c.iter().enumerate() {
                let (cx, cy, cz) = (cx_u as usize, cy_u as usize, cz_u as usize);
                for (id, &[dx_u, dy_u, dz_u]) in ket.tuples_d.iter().enumerate() {
                    let (dx, dy, dz) = (dx_u as usize, dy_u as usize, dz_u as usize);
                    let w_cd = pref * cd.norms[ic * ncd + id];
                    let base_cd = (ic * ncd + id) * n_tuv;
                    for tp in 0..=(cx + dx) {
                        let sgn_t = if tp & 1 == 1 { -1.0 } else { 1.0 };
                        let ec = sgn_t * cd.ex[(cx * jcd + dx) * tcd + tp];
                        if ec.abs() < 1.0e-22 {
                            continue;
                        }
                        for up in 0..=(cy + dy) {
                            let sgn_u = if up & 1 == 1 { -1.0 } else { 1.0 };
                            let ecy = ec * sgn_u * cd.ey[(cy * jcd + dy) * tcd + up];
                            if ecy.abs() < 1.0e-22 {
                                continue;
                            }
                            for vp in 0..=(cz + dz) {
                                let sgn_v = if vp & 1 == 1 { -1.0 } else { 1.0 };
                                let w_h = w_cd * ecy * sgn_v * cd.ez[(cz * jcd + dz) * tcd + vp];
                                if w_h.abs() < 1.0e-22 {
                                    continue;
                                }
                                for t in 0..=l_ab_1 {
                                    for u in 0..=(l_ab_1 - t) {
                                        let r_off = ((t + tp) * r_dim + (u + up)) * r_dim + vp;
                                        let c_off = base_cd + (t * dim_ab + u) * dim_ab;
                                        for v in 0..=(l_ab_1 - t - u) {
                                            sc.cd_r[c_off + v] += w_h * r_data[r_off + v];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            for (ia, &[ax_u, ay_u, az_u]) in bra.tuples_a.iter().enumerate() {
                let (ax, ay, az) = (ax_u as usize, ay_u as usize, az_u as usize);
                for (ib, &[bx_u, by_u, bz_u]) in bra.tuples_b.iter().enumerate() {
                    let (bx, by, bz) = (bx_u as usize, by_u as usize, bz_u as usize);
                    let w_ab = ab.norms[ia * ncb + ib];
                    let ab_base = ia * stride_a + ib * stride_b;
                    let ab_tx = ax + bx + 1;
                    let ab_uy = ay + by + 1;
                    let ab_vz = az + bz + 1;
                    for t in 0..=ab_tx {
                        let ex0 = if t <= ax + bx {
                            ab.ex[(ax * jab + bx) * tab + t]
                        } else {
                            0.0
                        };
                        let ex_r = ab.ex[(ax * jab + bx + 1) * tab + t] + bo[0] * ex0;
                        if ex0 == 0.0 && ex_r == 0.0 {
                            continue;
                        }
                        for u in 0..=ab_uy {
                            let ey0 = if u <= ay + by {
                                ab.ey[(ay * jab + by) * tab + u]
                            } else {
                                0.0
                            };
                            let ey_r = ab.ey[(ay * jab + by + 1) * tab + u] + bo[1] * ey0;
                            if ey0 == 0.0 && ey_r == 0.0 {
                                continue;
                            }
                            let c_rx = ex_r * ey0;
                            let c_ry = ex0 * ey_r;
                            let c_00 = ex0 * ey0;
                            let row_tu = (t * dim_ab + u) * dim_ab;
                            for v in 0..=ab_vz {
                                if t + u + v > l_ab_1 {
                                    break;
                                }
                                let ez0 = if v <= az + bz {
                                    ab.ez[(az * jab + bz) * tab + v]
                                } else {
                                    0.0
                                };
                                let ez_r = ab.ez[(az * jab + bz + 1) * tab + v] + bo[2] * ez0;
                                let wx = w_ab * c_rx * ez0;
                                let wy = w_ab * c_ry * ez0;
                                let wz = w_ab * c_00 * ez_r;
                                if wx == 0.0 && wy == 0.0 && wz == 0.0 {
                                    continue;
                                }
                                let tuv_off = row_tu + v;
                                for icd in 0..n_cd {
                                    let rv = sc.cd_r[icd * n_tuv + tuv_off];
                                    let idx = ab_base + icd;
                                    sc.mx[idx] += wx * rv;
                                    sc.my[idx] += wy * rv;
                                    sc.mz[idx] += wz * rv;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let rab = bra.rab;
    for w_b in &mut sc.w_cart {
        w_b.clear();
        w_b.resize(n_cart, 0.0);
    }
    for idx in 0..n_cart {
        let m = [sc.mx[idx], sc.my[idx], sc.mz[idx]];
        let wv = cross(rab, m);
        sc.w_cart[0][idx] = 0.5 * wv[0];
        sc.w_cart[1][idx] = 0.5 * wv[1];
        sc.w_cart[2][idx] = 0.5 * wv[2];
    }

    let _ = stride_c;
    if xf_a.is_none() && xf_b.is_none() && xf_c.is_none() && xf_d.is_none() {
        return Ok(&sc.w_cart);
    }
    for beta in 0..3 {
        apply_sph_4_into(
            &sc.w_cart[beta],
            nca,
            ncb,
            ncc,
            ncd,
            xf_a,
            xf_b,
            xf_c,
            xf_d,
            &mut sc.sph_a,
            &mut sc.sph_b,
            &mut sc.w_out[beta],
        );
    }
    Ok(&sc.w_out)
}

#[allow(clippy::too_many_arguments)]
fn apply_sph_4_into(
    src: &[f64],
    nca: usize,
    ncb: usize,
    ncc: usize,
    ncd: usize,
    xf_a: &Option<(usize, Vec<f64>)>,
    xf_b: &Option<(usize, Vec<f64>)>,
    xf_c: &Option<(usize, Vec<f64>)>,
    xf_d: &Option<(usize, Vec<f64>)>,
    buf_a: &mut Vec<f64>,
    buf_b: &mut Vec<f64>,
    out: &mut Vec<f64>,
) {
    buf_a.clear();
    buf_a.extend_from_slice(src);
    let (mut na, mut nb, mut nc, nd) = (nca, ncb, ncc, ncd);
    let mut use_a = true;

    if let Some((ra, ma)) = xf_a {
        let (cur, next) = (&*buf_a, &mut *buf_b);
        let rest = nb * nc * nd;
        next.clear();
        next.resize(ra * rest, 0.0);
        for i in 0..*ra {
            for ia in 0..na {
                let w = ma[i * na + ia];
                if w == 0.0 {
                    continue;
                }
                let s = &cur[ia * rest..(ia + 1) * rest];
                let d = &mut next[i * rest..(i + 1) * rest];
                for k in 0..rest {
                    d[k] += w * s[k];
                }
            }
        }
        na = *ra;
        use_a = false;
    }
    if let Some((rb, mb)) = xf_b {
        let (cur, next): (&[f64], &mut Vec<f64>) = if use_a {
            (&*buf_a, &mut *buf_b)
        } else {
            (&*buf_b, &mut *buf_a)
        };
        let cd = nc * nd;
        next.clear();
        next.resize(na * rb * cd, 0.0);
        for a in 0..na {
            for i in 0..*rb {
                for ib in 0..nb {
                    let w = mb[i * nb + ib];
                    if w == 0.0 {
                        continue;
                    }
                    let s_off = (a * nb + ib) * cd;
                    let d_off = (a * rb + i) * cd;
                    for k in 0..cd {
                        next[d_off + k] += w * cur[s_off + k];
                    }
                }
            }
        }
        nb = *rb;
        use_a = !use_a;
    }
    if let Some((rc, mc)) = xf_c {
        let (cur, next): (&[f64], &mut Vec<f64>) = if use_a {
            (&*buf_a, &mut *buf_b)
        } else {
            (&*buf_b, &mut *buf_a)
        };
        next.clear();
        next.resize(na * nb * rc * nd, 0.0);
        for ab in 0..(na * nb) {
            for i in 0..*rc {
                for ic in 0..nc {
                    let w = mc[i * nc + ic];
                    if w == 0.0 {
                        continue;
                    }
                    let s_off = (ab * nc + ic) * nd;
                    let d_off = (ab * rc + i) * nd;
                    for d in 0..nd {
                        next[d_off + d] += w * cur[s_off + d];
                    }
                }
            }
        }
        nc = *rc;
        use_a = !use_a;
    }
    if let Some((rd, md)) = xf_d {
        let cur: &[f64] = if use_a { buf_a } else { buf_b };
        out.clear();
        out.resize(na * nb * nc * rd, 0.0);
        for abc in 0..(na * nb * nc) {
            let s_off = abc * nd;
            let d_off = abc * rd;
            for i in 0..*rd {
                let mut acc = 0.0;
                for id in 0..nd {
                    acc += md[i * nd + id] * cur[s_off + id];
                }
                out[d_off + i] = acc;
            }
        }
    } else {
        let cur: &[f64] = if use_a { buf_a } else { buf_b };
        out.clear();
        out.extend_from_slice(cur);
    }
}
