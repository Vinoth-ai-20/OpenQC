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

use crate::hermite::{HermiteCoulombTable, HermiteE1D, hermite_e_1d};
use crate::spherical::cartesian_to_spherical_matrix;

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
                                        ez0 * (rx_c * ex_d * ey_ro - ry_c * ex0 * ey_r_times_d);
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
