//! Exact analytical one-electron magnetic integrals for nuclear magnetic shielding (`NMR`):
//! - Orbital angular momentum relative to gauge origin $\mathbf{O}$: $\langle \mu | [(\mathbf{r} - \mathbf{O}) \times \nabla]_\alpha | \nu \rangle$
//! - Paramagnetic spin-orbit (`PSO`) at nucleus $\mathbf{C}$: $\langle \mu | [(\mathbf{r} - \mathbf{C}) \times \nabla]_\alpha / |\mathbf{r} - \mathbf{C}|^3 | \nu \rangle$
//! - Diamagnetic shielding tensor at $(\mathbf{C}, \mathbf{O})$: $\langle \mu | [(\mathbf{r}-\mathbf{O})\cdot(\mathbf{r}-\mathbf{C})\delta_{\alpha\beta} - (r_\alpha - O_\alpha)(r_\beta - C_\beta)] / |\mathbf{r} - \mathbf{C}|^3 | \nu \rangle$

use std::f64::consts::PI;

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use quantum_types::Result;

use crate::hermite::{HermiteCoulombTable, HermiteE1D, hermite_e_1d};
use crate::spherical::cartesian_to_spherical_matrix;

/// Magnetic integral bundle evaluated for one gauge origin $\mathbf{O}$ (`3` components) and
/// per-nucleus PSO (`3` components) & diamagnetic (`3 x 3` tensor) operators.
#[derive(Debug, Clone)]
pub struct NmrIntegrals {
    pub gauge_origin_bohr: [f64; 3],
    /// Angular momentum $\langle \mu | [(\mathbf{r}-\mathbf{O})\times\nabla]_\alpha | \nu \rangle$ (`[Lx, Ly, Lz]`).
    pub angular_momentum: [Matrix64; 3],
    /// Per-atom PSO $\langle \mu | [(\mathbf{r}-\mathbf{R}_A)\times\nabla]_\alpha / r_A^3 | \nu \rangle$.
    pub pso_per_atom: Vec<[Matrix64; 3]>,
    /// Per-atom diamagnetic tensor $\langle \mu | [(\mathbf{r}-\mathbf{O})\cdot(\mathbf{r}-\mathbf{R}_A)\delta_{\alpha\beta} - (r_\alpha - O_\alpha)(r_\beta - R_{A,\beta})] / r_A^3 | \nu \rangle$ (`[alpha * 3 + beta]`).
    pub dia_per_atom: Vec<[Matrix64; 9]>,
}

/// Compute exact analytical magnetic NMR integral matrices across all atoms at the chosen gauge origin `O`.
pub fn compute_nmr_integrals(
    basis: &BasisSet,
    atom_positions_bohr: &[[f64; 3]],
    gauge_origin_bohr: [f64; 3],
) -> Result<NmrIntegrals> {
    let n = basis.n_basis();
    let n_atoms = atom_positions_bohr.len();
    let n_shells = basis.shells.len();

    let mut l_mats = [
        Matrix64::zeros(n, n),
        Matrix64::zeros(n, n),
        Matrix64::zeros(n, n),
    ];
    let mut pso_mats: Vec<[Matrix64; 3]> = (0..n_atoms)
        .map(|_| {
            [
                Matrix64::zeros(n, n),
                Matrix64::zeros(n, n),
                Matrix64::zeros(n, n),
            ]
        })
        .collect();
    let mut dia_mats: Vec<[Matrix64; 9]> = (0..n_atoms)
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

            let (l_blk, pso_blk, dia_blk) =
                shell_pair_nmr(sa, sb, atom_positions_bohr, gauge_origin_bohr)?;

            for r in 0..na {
                for c in 0..nb {
                    let k = r * nb + c;
                    for comp in 0..3 {
                        l_mats[comp].set(off_a + r, off_b + c, l_blk[comp][k]);
                    }
                    for a in 0..n_atoms {
                        for comp in 0..3 {
                            pso_mats[a][comp].set(off_a + r, off_b + c, pso_blk[a][comp][k]);
                        }
                        for comp in 0..9 {
                            dia_mats[a][comp].set(off_a + r, off_b + c, dia_blk[a][comp][k]);
                        }
                    }
                }
            }
        }
    }

    Ok(NmrIntegrals {
        gauge_origin_bohr,
        angular_momentum: l_mats,
        pso_per_atom: pso_mats,
        dia_per_atom: dia_mats,
    })
}

#[allow(clippy::type_complexity)]
fn shell_pair_nmr(
    sa: &ContractedShell,
    sb: &ContractedShell,
    atom_positions: &[[f64; 3]],
    gauge_o: [f64; 3],
) -> Result<([Vec<f64>; 3], Vec<[Vec<f64>; 3]>, Vec<[Vec<f64>; 9]>)> {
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

    let mut l_cart = [vec![0.0; n_pair], vec![0.0; n_pair], vec![0.0; n_pair]];
    let mut pso_cart: Vec<[Vec<f64>; 3]> = (0..n_atoms)
        .map(|_| [vec![0.0; n_pair], vec![0.0; n_pair], vec![0.0; n_pair]])
        .collect();
    let mut dia_cart: Vec<[Vec<f64>; 9]> = (0..n_atoms)
        .map(|_| std::array::from_fn(|_| vec![0.0; n_pair]))
        .collect();

    // Need Hermite E up to lb + 1 on ket (from (r - O) and d/dr on ket)
    let l_tot_max = la + lb + 2;

    for pa in &sa.primitives {
        let alpha_a = pa.exponent;
        for pb in &sb.primitives {
            let alpha_b = pb.exponent;
            let p = alpha_a + alpha_b;
            let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
            let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
            let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

            let ex = hermite_e_1d(la, lb + 1, alpha_a, alpha_b, a_pos[0], b_pos[0]);
            let ey = hermite_e_1d(la, lb + 1, alpha_a, alpha_b, a_pos[1], b_pos[1]);
            let ez = hermite_e_1d(la, lb + 1, alpha_a, alpha_b, a_pos[2], b_pos[2]);

            let pref_ovlp = (PI / p).powf(1.5);
            let pref_coul = 2.0 * PI / p;

            let r_tables: Vec<HermiteCoulombTable> = atom_positions
                .iter()
                .map(|c| {
                    HermiteCoulombTable::compute(l_tot_max, p, [px - c[0], py - c[1], pz - c[2]])
                })
                .collect();

            for (ia, &[ax_u, ay_u, az_u]) in tuples_a.iter().enumerate() {
                let norm_a = cartesian_normalization(alpha_a, ax_u, ay_u, az_u);
                let ax = ax_u as usize;
                let ay = ay_u as usize;
                let az = az_u as usize;

                for (ib, &[bx_u, by_u, bz_u]) in tuples_b.iter().enumerate() {
                    let norm_b = cartesian_normalization(alpha_b, bx_u, by_u, bz_u);
                    let w = pa.coefficient * pb.coefficient * norm_a * norm_b;
                    let bx = bx_u as usize;
                    let by = by_u as usize;
                    let bz = bz_u as usize;
                    let k = ia * ncb + ib;

                    // Overlap 0th moments and ket shift / derivative 1D integrals (order t=0)
                    let sx = ex.get(ax, bx, 0);
                    let sy = ey.get(ay, by, 0);
                    let sz = ez.get(az, bz, 0);

                    let rx = ex.get(ax, bx + 1, 0) + (b_pos[0] - gauge_o[0]) * sx;
                    let ry = ey.get(ay, by + 1, 0) + (b_pos[1] - gauge_o[1]) * sy;
                    let rz = ez.get(az, bz + 1, 0) + (b_pos[2] - gauge_o[2]) * sz;

                    let dx = ket_deriv_1d_t0(&ex, ax, bx, alpha_b);
                    let dy = ket_deriv_1d_t0(&ey, ay, by, alpha_b);
                    let dz = ket_deriv_1d_t0(&ez, az, bz, alpha_b);

                    let w_ovlp = w * pref_ovlp;
                    // L = (r - O) x nabla
                    l_cart[0][k] += w_ovlp * sx * (ry * dz - rz * dy);
                    l_cart[1][k] += w_ovlp * sy * (rz * dx - rx * dz);
                    l_cart[2][k] += w_ovlp * sz * (rx * dy - ry * dx);

                    let w_coul = w * pref_coul;
                    let bo = [
                        b_pos[0] - gauge_o[0],
                        b_pos[1] - gauge_o[1],
                        b_pos[2] - gauge_o[2],
                    ];

                    // Precompute Hermite coefficients for base, d/dr_ket, and (r - O) ket-shifted
                    let t_max_x = ax + bx + 1;
                    let u_max_y = ay + by + 1;
                    let v_max_z = az + bz + 1;

                    for (atom_idx, r_tab) in r_tables.iter().enumerate() {
                        // Compute vector <a | [(r - C) / r_C^3] * op | b> via -nabla_P R_{tuv}
                        let mut pso_acc = [0.0_f64; 3];
                        // D_tensor[alpha * 3 + beta] = <a | (r_alpha - O_alpha) (r_beta - C_beta) / r_C^3 | b>
                        let mut d_tens = [0.0_f64; 9];

                        for t in 0..=t_max_x {
                            let ex0 = if t <= ax + bx { ex.get(ax, bx, t) } else { 0.0 };
                            let ex_d = ket_deriv_e(&ex, ax, bx, t, alpha_b);
                            let ex_r = ex.get(ax, bx + 1, t) + bo[0] * ex0;
                            for u in 0..=u_max_y {
                                let ey0 = if u <= ay + by { ey.get(ay, by, u) } else { 0.0 };
                                let ey_d = ket_deriv_e(&ey, ay, by, u, alpha_b);
                                let ey_r = ey.get(ay, by + 1, u) + bo[1] * ey0;
                                for v in 0..=v_max_z {
                                    let ez0 = if v <= az + bz { ez.get(az, bz, v) } else { 0.0 };
                                    let ez_d = ket_deriv_e(&ez, az, bz, v, alpha_b);
                                    let ez_r = ez.get(az, bz + 1, v) + bo[2] * ez0;

                                    // -(r - C) / r_C^3 -> -R_{t+1, u, v} etc. (with +1 sign: -( -R ) = +? NO: < (x-Cx)/r^3 > = -R_{t+1,u,v}!)
                                    let rx_c = -r_tab.get(t + 1, u, v);
                                    let ry_c = -r_tab.get(t, u + 1, v);
                                    let rz_c = -r_tab.get(t, u, v + 1);

                                    // PSO_x = < (y - Cy)/r^3 d/dz - (z - Cz)/r^3 d/dy >
                                    pso_acc[0] += ex0 * (ry_c * ey0 * ez_d - rz_c * ey_d * ez0);
                                    pso_acc[1] += ey0 * (rz_c * ex_d * ez0 - rx_c * ex0 * ez_d);
                                    pso_acc[2] += ez0 * (rx_c * ex0 * ey_d - ry_c * ex_d * ey0);

                                    // D_{alpha, beta} = < (r_alpha - O_alpha) (r_beta - C_beta) / r_C^3 >
                                    let r_c = [rx_c, ry_c, rz_c];
                                    let ox = ex_r * ey0 * ez0;
                                    let oy = ex0 * ey_r * ez0;
                                    let oz = ex0 * ey0 * ez_r;
                                    let o_vec = [ox, oy, oz];
                                    for a_axis in 0..3 {
                                        for b_axis in 0..3 {
                                            d_tens[a_axis * 3 + b_axis] +=
                                                o_vec[a_axis] * r_c[b_axis];
                                        }
                                    }
                                }
                            }
                        }

                        for comp in 0..3 {
                            pso_cart[atom_idx][comp][k] += w_coul * pso_acc[comp];
                        }
                        let trace_d = d_tens[0] + d_tens[4] + d_tens[8];
                        for a_axis in 0..3 {
                            for b_axis in 0..3 {
                                let delta = if a_axis == b_axis { trace_d } else { 0.0 };
                                dia_cart[atom_idx][a_axis * 3 + b_axis][k] +=
                                    w_coul * (delta - d_tens[a_axis * 3 + b_axis]);
                            }
                        }
                    }
                }
            }
        }
    }

    // Spherical-harmonic backtransformation if d/f/g spherical shells present
    let need_a = sa.is_spherical && sa.angular_momentum.0 >= 2;
    let need_b = sb.is_spherical && sb.angular_momentum.0 >= 2;
    if !need_a && !need_b {
        return Ok((l_cart, pso_cart, dia_cart));
    }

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
    let xform = |blk: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; na * nb];
        for i in 0..na {
            for j in 0..nb {
                let mut acc = 0.0;
                for ia in 0..nca {
                    let wa = match &ca {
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
                        let wb = match &cb {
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
    };

    let l_sph = [xform(&l_cart[0]), xform(&l_cart[1]), xform(&l_cart[2])];
    let pso_sph: Vec<[Vec<f64>; 3]> = pso_cart
        .iter()
        .map(|arr| [xform(&arr[0]), xform(&arr[1]), xform(&arr[2])])
        .collect();
    let dia_sph: Vec<[Vec<f64>; 9]> = dia_cart
        .iter()
        .map(|arr| std::array::from_fn(|c| xform(&arr[c])))
        .collect();

    Ok((l_sph, pso_sph, dia_sph))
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
