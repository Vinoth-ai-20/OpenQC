//! Adiabatic TD-DFT exchange-correlation kernel ($f_{\text{xc}}$) quadrature grid evaluator
//! for closed-shell singlet TDA and Casida RPA excited states.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use molecular_integrals::cartesian_to_spherical_matrix;
use molecule_model::Molecule;
use rayon::prelude::*;

use crate::grid::{GridLevel, MolecularGrid};
use crate::xc::XcFunctional;
use crate::xc::evaluate_xc_point;

/// Precomputed spin-unpolarized TD-DFT XC coupling weights $(f_{\rho\rho}, f_{\rho\sigma}, f_{\sigma\sigma}, v_\sigma)$
/// together with ground-state density gradient $\nabla\rho_0$ and MO values/gradients on the grid.
#[derive(Debug, Clone)]
pub struct GridFxcData {
    pub grid_weights: Vec<f64>,
    pub grad_rho0: Vec<[f64; 3]>,
    pub f_rr: Vec<f64>,
    pub f_rg: Vec<f64>,
    pub f_gg: Vec<f64>,
    pub v_sigma: Vec<f64>,
    pub is_gga: bool,
}

/// Evaluate $(f_{\rho\rho}, f_{\rho\sigma}, f_{\sigma\sigma}, v_\sigma)$ on the molecular quadrature grid
/// for a closed-shell RKS density matrix $P_{\text{tot}}$.
#[must_use]
pub fn build_fxc_grid_data(
    molecule: &Molecule,
    basis: &BasisSet,
    grid_level: GridLevel,
    functional: XcFunctional,
    p_tot: &Matrix64,
) -> (MolecularGrid, GridFxcData) {
    let grid = MolecularGrid::build(molecule, grid_level);
    let n = basis.n_basis();
    let is_gga = functional.is_gga();
    let p_vec: Vec<f64> = (0..n)
        .flat_map(|r| (0..n).map(move |c| p_tot.get(r, c)).collect::<Vec<_>>())
        .collect();
    let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("valid L"))
            } else {
                None
            }
        })
        .collect();

    let n_pts = grid.points.len();
    let chunk_size = 256;
    let results: Vec<(f64, [f64; 3], f64, f64, f64, f64)> = grid
        .points
        .par_chunks(chunk_size)
        .flat_map_iter(|chunk| {
            let mut phi = vec![0.0; n];
            let mut gx = vec![0.0; n];
            let mut gy = vec![0.0; n];
            let mut gz = vec![0.0; n];
            let mut p_phi = vec![0.0; n];
            let mut out = Vec::with_capacity(chunk.len());

            for pt in chunk {
                eval_ao(
                    pt.coords_bohr,
                    basis,
                    &sph_mats,
                    is_gga,
                    &mut phi,
                    &mut gx,
                    &mut gy,
                    &mut gz,
                );
                for r in 0..n {
                    let row = &p_vec[r * n..(r + 1) * n];
                    let mut acc = 0.0;
                    for c in 0..n {
                        acc += row[c] * phi[c];
                    }
                    p_phi[r] = acc;
                }
                let mut rho = 0.0;
                let mut gr = [0.0; 3];
                for u in 0..n {
                    rho += phi[u] * p_phi[u];
                    if is_gga {
                        gr[0] += 2.0 * gx[u] * p_phi[u];
                        gr[1] += 2.0 * gy[u] * p_phi[u];
                        gr[2] += 2.0 * gz[u] * p_phi[u];
                    }
                }
                if rho < 1.0e-12 {
                    out.push((pt.weight, gr, 0.0, 0.0, 0.0, 0.0));
                    continue;
                }
                let gamma = gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2];
                let (v_sig, f_rr, f_rg, f_gg) = eval_point_fxc_fd4(functional, rho, gamma, is_gga);
                out.push((pt.weight, gr, f_rr, f_rg, f_gg, v_sig));
            }
            out
        })
        .collect();

    let mut grid_weights = Vec::with_capacity(n_pts);
    let mut grad_rho0 = Vec::with_capacity(n_pts);
    let mut f_rr = Vec::with_capacity(n_pts);
    let mut f_rg = Vec::with_capacity(n_pts);
    let mut f_gg = Vec::with_capacity(n_pts);
    let mut v_sigma = Vec::with_capacity(n_pts);
    for (w, gr, rr, rg, gg, vs) in results {
        grid_weights.push(w);
        grad_rho0.push(gr);
        f_rr.push(rr);
        f_rg.push(rg);
        f_gg.push(gg);
        v_sigma.push(vs);
    }

    (
        grid,
        GridFxcData {
            grid_weights,
            grad_rho0,
            f_rr,
            f_rg,
            f_gg,
            v_sigma,
            is_gga,
        },
    )
}

/// Evaluate $(v_\sigma, f_{\rho\rho}, f_{\rho\sigma}, f_{\sigma\sigma})$ at unpolarized $(\rho, \gamma)$
/// using 4-point central finite differences of analytical $(v_\rho, v_\sigma)$ ($O(h^4)$ error $\sim 10^{-16}$).
fn eval_point_fxc_fd4(
    func: XcFunctional,
    rho: f64,
    gamma: f64,
    is_gga: bool,
) -> (f64, f64, f64, f64) {
    let eval_vr_vs = |r: f64, g: f64| -> (f64, f64) {
        let ra = 0.5 * r.max(1.0e-15);
        let ga = 0.25 * g.max(0.0);
        let xc = evaluate_xc_point(func, ra, ra, ga, ga, ga);
        let vs = 0.25 * (2.0 * xc.v_gamma_aa + xc.v_gamma_ab);
        (xc.v_rho_alpha, vs)
    };

    let (_, v_sig) = eval_vr_vs(rho, gamma);

    // Relative finite-difference steps prevent catastrophic overshoot on diffuse tail grids (gamma ~ 1e-12)
    let hr = 1.0e-4 * rho;
    let r_m2 = eval_vr_vs(rho - 2.0 * hr, gamma).0;
    let r_m1 = eval_vr_vs(rho - hr, gamma).0;
    let r_p1 = eval_vr_vs(rho + hr, gamma).0;
    let r_p2 = eval_vr_vs(rho + 2.0 * hr, gamma).0;
    let f_rr = (r_m2 - 8.0 * r_m1 + 8.0 * r_p1 - r_p2) / (12.0 * hr);

    if !is_gga {
        return (0.0, f_rr, 0.0, 0.0);
    }

    if gamma < 1.0e-22 {
        return (v_sig, f_rr, 0.0, 0.0);
    }

    let hg = 1.0e-4 * gamma;
    let g_m2 = eval_vr_vs(rho, gamma - 2.0 * hg);
    let g_m1 = eval_vr_vs(rho, gamma - hg);
    let g_p1 = eval_vr_vs(rho, gamma + hg);
    let g_p2 = eval_vr_vs(rho, gamma + 2.0 * hg);
    let f_rg = (g_m2.0 - 8.0 * g_m1.0 + 8.0 * g_p1.0 - g_p2.0) / (12.0 * hg);
    let f_gg = (g_m2.1 - 8.0 * g_m1.1 + 8.0 * g_p1.1 - g_p2.1) / (12.0 * hg);

    (v_sig, f_rr, f_rg, f_gg)
}

/// Evaluate AO values and gradients across all grid points in parallel and assemble the singlet
/// $f_{\text{xc}}$ matrix $K^{\text{xc}}_{ia, jb}$ ($N_{\text{ov}} \times N_{\text{ov}}$).
#[allow(clippy::too_many_arguments)]
pub fn build_singlet_fxc_matrix(
    basis: &BasisSet,
    grid: &MolecularGrid,
    fxc: &GridFxcData,
    c_occ_row_major: &[f64],
    c_virt_row_major: &[f64],
    n_occ: usize,
    n_virt: usize,
) -> Matrix64 {
    let n_basis = basis.n_basis();
    let n_ov = n_occ * n_virt;
    let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("valid L"))
            } else {
                None
            }
        })
        .collect();

    let chunk_size = 128;
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(grid.points.len());
    for i in 0..grid.points.len() {
        pairs.push((i, i));
    }
    let _ = pairs;

    let indices: Vec<usize> = (0..grid.points.len()).collect();
    let k_flat = indices
        .par_chunks(chunk_size)
        .fold(
            || vec![0.0_f64; n_ov * n_ov],
            |mut k_acc, chunk| {
                let mut phi = vec![0.0; n_basis];
                let mut gx = vec![0.0; n_basis];
                let mut gy = vec![0.0; n_basis];
                let mut gz = vec![0.0; n_basis];

                let mut psi_o = vec![0.0; n_occ];
                let mut psi_v = vec![0.0; n_virt];
                let mut gxo = vec![0.0; n_occ];
                let mut gyo = vec![0.0; n_occ];
                let mut gzo = vec![0.0; n_occ];
                let mut gxv = vec![0.0; n_virt];
                let mut gyv = vec![0.0; n_virt];
                let mut gzv = vec![0.0; n_virt];

                let mut m_ov = vec![0.0; n_ov];
                let mut gx_ov = vec![0.0; n_ov];
                let mut gy_ov = vec![0.0; n_ov];
                let mut gz_ov = vec![0.0; n_ov];
                let mut s_ov = vec![0.0; n_ov];

                for &g_idx in chunk {
                    let w = fxc.grid_weights[g_idx];
                    let f_rr = fxc.f_rr[g_idx];
                    let f_rg = fxc.f_rg[g_idx];
                    let f_gg = fxc.f_gg[g_idx];
                    let v_sig = fxc.v_sigma[g_idx];
                    if (w * (f_rr.abs() + f_rg.abs() + f_gg.abs() + v_sig.abs())) < 1.0e-18 {
                        continue;
                    }

                    eval_ao(
                        grid.points[g_idx].coords_bohr,
                        basis,
                        &sph_mats,
                        fxc.is_gga,
                        &mut phi,
                        &mut gx,
                        &mut gy,
                        &mut gz,
                    );

                    // MO values & gradients at point g_idx
                    psi_o.fill(0.0);
                    psi_v.fill(0.0);
                    for mu in 0..n_basis {
                        let p = phi[mu];
                        let o_row = &c_occ_row_major[mu * n_occ..(mu + 1) * n_occ];
                        for i in 0..n_occ {
                            psi_o[i] += o_row[i] * p;
                        }
                        let v_row = &c_virt_row_major[mu * n_virt..(mu + 1) * n_virt];
                        for a in 0..n_virt {
                            psi_v[a] += v_row[a] * p;
                        }
                    }

                    if fxc.is_gga {
                        gxo.fill(0.0);
                        gyo.fill(0.0);
                        gzo.fill(0.0);
                        gxv.fill(0.0);
                        gyv.fill(0.0);
                        gzv.fill(0.0);
                        for mu in 0..n_basis {
                            let (px, py, pz) = (gx[mu], gy[mu], gz[mu]);
                            let o_row = &c_occ_row_major[mu * n_occ..(mu + 1) * n_occ];
                            for i in 0..n_occ {
                                gxo[i] += o_row[i] * px;
                                gyo[i] += o_row[i] * py;
                                gzo[i] += o_row[i] * pz;
                            }
                            let v_row = &c_virt_row_major[mu * n_virt..(mu + 1) * n_virt];
                            for a in 0..n_virt {
                                gxv[a] += v_row[a] * px;
                                gyv[a] += v_row[a] * py;
                                gzv[a] += v_row[a] * pz;
                            }
                        }

                        let gr0 = fxc.grad_rho0[g_idx];
                        for i in 0..n_occ {
                            let (oi, ox, oy, oz) = (psi_o[i], gxo[i], gyo[i], gzo[i]);
                            for a in 0..n_virt {
                                let k = i * n_virt + a;
                                m_ov[k] = oi * psi_v[a];
                                let ux = ox * psi_v[a] + oi * gxv[a];
                                let uy = oy * psi_v[a] + oi * gyv[a];
                                let uz = oz * psi_v[a] + oi * gzv[a];
                                gx_ov[k] = ux;
                                gy_ov[k] = uy;
                                gz_ov[k] = uz;
                                s_ov[k] = gr0[0] * ux + gr0[1] * uy + gr0[2] * uz;
                            }
                        }

                        let c_rr = 2.0 * w * f_rr;
                        let c_rg = 4.0 * w * f_rg;
                        let c_gg = 8.0 * w * f_gg;
                        let c_vs = 4.0 * w * v_sig;

                        for p in 0..n_ov {
                            let mp = m_ov[p];
                            let sp = s_ov[p];
                            let (px, py, pz) = (gx_ov[p], gy_ov[p], gz_ov[p]);
                            let m_wt = c_rr * mp + c_rg * sp;
                            let s_wt = c_rg * mp + c_gg * sp;
                            let row = &mut k_acc[p * n_ov..(p + 1) * n_ov];
                            for q in 0..=p {
                                row[q] += m_wt * m_ov[q]
                                    + s_wt * s_ov[q]
                                    + c_vs * (px * gx_ov[q] + py * gy_ov[q] + pz * gz_ov[q]);
                            }
                        }
                    } else {
                        for i in 0..n_occ {
                            let oi = psi_o[i];
                            for a in 0..n_virt {
                                m_ov[i * n_virt + a] = oi * psi_v[a];
                            }
                        }
                        let c_rr = 2.0 * w * f_rr;
                        for p in 0..n_ov {
                            let m_wt = c_rr * m_ov[p];
                            let row = &mut k_acc[p * n_ov..(p + 1) * n_ov];
                            for q in 0..=p {
                                row[q] += m_wt * m_ov[q];
                            }
                        }
                    }
                }
                k_acc
            },
        )
        .reduce(
            || vec![0.0_f64; n_ov * n_ov],
            |mut a, b| {
                for idx in 0..a.len() {
                    a[idx] += b[idx];
                }
                a
            },
        );

    let mut out = Matrix64::zeros(n_ov, n_ov);
    for p in 0..n_ov {
        for q in 0..=p {
            let v = k_flat[p * n_ov + q];
            out.set(p, q, v);
            out.set(q, p, v);
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn eval_ao(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        let nf = shell.n_functions();
        eval_shell(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            need_grad,
            &mut phi_out[off..off + nf],
            &mut gx_out[off..off + nf],
            &mut gy_out[off..off + nf],
            &mut gz_out[off..off + nf],
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_shell(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let dx = r[0] - shell.center_bohr.0[0];
    let dy = r[1] - shell.center_bohr.0[1];
    let dz = r[2] - shell.center_bohr.0[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    let tuples = cartesian_tuples(shell.angular_momentum.0);
    let nc = tuples.len();
    let mut c_val = vec![0.0; nc];
    let mut c_gx = vec![0.0; nc];
    let mut c_gy = vec![0.0; nc];
    let mut c_gz = vec![0.0; nc];

    for prim in &shell.primitives {
        let exp_val = (-prim.exponent * r2).exp();
        if exp_val < 1.0e-18 {
            continue;
        }
        let rad = prim.coefficient * exp_val;
        let two_a = 2.0 * prim.exponent;
        for (ic, &[lx, ly, lz]) in tuples.iter().enumerate() {
            let norm = cartesian_normalization(prim.exponent, lx, ly, lz);
            let w = rad * norm;
            let px = dx.powi(i32::from(lx));
            let py = dy.powi(i32::from(ly));
            let pz = dz.powi(i32::from(lz));
            c_val[ic] += w * px * py * pz;
            if need_grad {
                let dpx = if lx > 0 {
                    f64::from(lx) * dx.powi(i32::from(lx - 1))
                } else {
                    0.0
                } - two_a * dx * px;
                let dpy = if ly > 0 {
                    f64::from(ly) * dy.powi(i32::from(ly - 1))
                } else {
                    0.0
                } - two_a * dy * py;
                let dpz = if lz > 0 {
                    f64::from(lz) * dz.powi(i32::from(lz - 1))
                } else {
                    0.0
                } - two_a * dz * pz;
                c_gx[ic] += w * dpx * py * pz;
                c_gy[ic] += w * px * dpy * pz;
                c_gz[ic] += w * px * py * dpz;
            }
        }
    }

    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut v = 0.0;
            let (mut vx, mut vy, mut vz) = (0.0, 0.0, 0.0);
            for j in 0..nc {
                let m = mat[i * nc + j];
                v += m * c_val[j];
                if need_grad {
                    vx += m * c_gx[j];
                    vy += m * c_gy[j];
                    vz += m * c_gz[j];
                }
            }
            phi_out[i] = v;
            if need_grad {
                gx_out[i] = vx;
                gy_out[i] = vy;
                gz_out[i] = vz;
            }
        }
    } else {
        phi_out.copy_from_slice(&c_val);
        if need_grad {
            gx_out.copy_from_slice(&c_gx);
            gy_out.copy_from_slice(&c_gy);
            gz_out.copy_from_slice(&c_gz);
        }
    }
}
