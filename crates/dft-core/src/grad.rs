//! Analytical nuclear gradients of Kohn-Sham exchange-correlation energy $E_{\text{xc}}$
//! including AO basis-center derivatives, grid-translation terms, and Becke weight derivatives.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use molecular_integrals::cartesian_to_spherical_matrix;
use molecule_model::Molecule;
use rayon::prelude::*;

use crate::grid::MolecularGrid;
use crate::xc::{XcFunctional, evaluate_xc_point_meta};

/// Compute analytical nuclear gradient $\partial E_{\text{xc}} / \partial \mathbf{R}_A$
/// for a converged density `(p_alpha, p_beta)`. For restricted RKS, pass `p_alpha = P_tot / 2`
/// and `p_beta = None`.
#[must_use]
pub fn xc_gradient_contraction(
    molecule: &Molecule,
    basis: &BasisSet,
    grid: &MolecularGrid,
    functional: XcFunctional,
    p_alpha: &Matrix64,
    p_beta: Option<&Matrix64>,
) -> Vec<[f64; 3]> {
    xc_gradient_contraction_with_threshold(
        molecule, basis, grid, functional, p_alpha, p_beta, 1.0e-12,
    )
}

/// Analytical nuclear XC gradient with configurable AO radial screening threshold
/// (`0.0` disables screening).
#[must_use]
pub fn xc_gradient_contraction_with_threshold(
    molecule: &Molecule,
    basis: &BasisSet,
    grid: &MolecularGrid,
    functional: XcFunctional,
    p_alpha: &Matrix64,
    p_beta: Option<&Matrix64>,
    ao_screen_tol: f64,
) -> Vec<[f64; 3]> {
    let n_atoms = molecule.atoms.len();
    let n = basis.n_basis();
    let polarized = p_beta.is_some();
    let spin_scale = if polarized { 1.0 } else { 2.0 };
    let is_gga = functional.is_gga();
    let is_meta = functional.is_meta_gga();

    let pa_vec = to_row_major(p_alpha);
    let pb_vec = p_beta.map(to_row_major).unwrap_or_default();

    let shell_atoms: Vec<usize> = basis.shells.iter().map(|s| s.atom_index).collect();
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

    // Precompute Becke geometry tables for analytical weight derivatives
    let mut radii = vec![2.0_f64; n_atoms];
    // Reuse identical Bragg radii via MolecularGrid formula
    let mut dists = vec![vec![0.0; n_atoms]; n_atoms];
    let mut dir_atoms = vec![vec![[0.0; 3]; n_atoms]; n_atoms];
    let mut a_ij = vec![vec![0.0; n_atoms]; n_atoms];
    if n_atoms > 1 {
        let tab_radii = crate::grid::bragg_radii();
        for (i, atom) in molecule.atoms.iter().enumerate() {
            let z = usize::from(atom.element.atomic_number);
            radii[i] = tab_radii.get(z).copied().unwrap_or(2.0);
        }
        for i in 0..n_atoms {
            let ri = molecule.atoms[i].position_bohr.0;
            for j in (i + 1)..n_atoms {
                let rj = molecule.atoms[j].position_bohr.0;
                let dx = ri[0] - rj[0];
                let dy = ri[1] - rj[1];
                let dz = ri[2] - rj[2];
                let d = (dx * dx + dy * dy + dz * dz).sqrt();
                dists[i][j] = d;
                dists[j][i] = d;
                if d > 1.0e-14 {
                    dir_atoms[i][j] = [dx / d, dy / d, dz / d];
                    dir_atoms[j][i] = [-dx / d, -dy / d, -dz / d];
                }
                let chi = (radii[i] / radii[j]).sqrt();
                let u = (chi - 1.0) / (chi + 1.0);
                let a = (u / (u * u - 1.0)).clamp(-0.5, 0.5);
                a_ij[i][j] = a;
                a_ij[j][i] = -a;
            }
        }
    }

    let r_cuts = crate::ks::shell_cutoff_radii(basis, ao_screen_tol, true, is_gga);
    let chunk_size = crate::grid::XC_BATCH_SIZE;
    grid.points
        .par_chunks(chunk_size)
        .map(|chunk| {
            let mut g_local = vec![[0.0; 3]; n_atoms];
            let mut coords = Vec::with_capacity(chunk.len());
            for pt in chunk {
                coords.push(pt.coords_bohr);
            }
            let (active_shells, active_aos) =
                crate::ks::batch_active_shells_and_aos(basis, &r_cuts, &coords);
            let m = active_aos.len();
            if m == 0 {
                return g_local;
            }
            let mut pa_sub = vec![0.0_f64; m * m];
            for (r, &gr) in active_aos.iter().enumerate() {
                for (c, &gc) in active_aos.iter().enumerate() {
                    pa_sub[r * m + c] = pa_vec[gr * n + gc];
                }
            }
            let pb_sub = if polarized {
                let mut v = vec![0.0_f64; m * m];
                for (r, &gr) in active_aos.iter().enumerate() {
                    for (c, &gc) in active_aos.iter().enumerate() {
                        v[r * m + c] = pb_vec[gr * n + gc];
                    }
                }
                v
            } else {
                Vec::new()
            };

            let mut phi = vec![0.0; m];
            let mut gx = vec![0.0; m];
            let mut gy = vec![0.0; m];
            let mut gz = vec![0.0; m];
            let mut hxx = vec![0.0; m];
            let mut hyy = vec![0.0; m];
            let mut hzz = vec![0.0; m];
            let mut hxy = vec![0.0; m];
            let mut hxz = vec![0.0; m];
            let mut hyz = vec![0.0; m];

            let mut sa = vec![0.0; m];
            let mut sb = vec![0.0; m];
            let mut ta = vec![0.0; m];
            let mut tb = vec![0.0; m];
            let mut vga = vec![0.0; m];
            let mut vgb = vec![0.0; m];
            let mut sax = vec![0.0; m];
            let mut say = vec![0.0; m];
            let mut saz = vec![0.0; m];
            let mut sbx = vec![0.0; m];
            let mut sby = vec![0.0; m];
            let mut sbz = vec![0.0; m];

            // Becke weight scratch
            let mut r_atoms = vec![0.0; n_atoms];
            let mut e_atoms = vec![[0.0; 3]; n_atoms];
            let mut p_cells = vec![1.0; n_atoms];
            let mut dln_p = vec![[0.0; 3]; n_atoms * n_atoms];
            let mut sum_d = vec![[0.0; 3]; n_atoms];

            for pt in chunk {
                eval_ao_val_grad_hess(
                    pt.coords_bohr,
                    basis,
                    &sph_mats,
                    &active_shells,
                    is_gga,
                    &mut phi,
                    &mut gx,
                    &mut gy,
                    &mut gz,
                    &mut hxx,
                    &mut hyy,
                    &mut hzz,
                    &mut hxy,
                    &mut hxz,
                    &mut hyz,
                );

                // sa = Pa_sub * phi, sb = Pb_sub * phi
                matvec(&pa_sub, &phi, &mut sa, m);
                if polarized {
                    matvec(&pb_sub, &phi, &mut sb, m);
                }

                let mut rho_a = 0.0;
                let mut rho_b = 0.0;
                let mut gra = [0.0; 3];
                let mut grb = [0.0; 3];
                for u in 0..m {
                    rho_a += phi[u] * sa[u];
                    if is_gga {
                        gra[0] += 2.0 * gx[u] * sa[u];
                        gra[1] += 2.0 * gy[u] * sa[u];
                        gra[2] += 2.0 * gz[u] * sa[u];
                    }
                    if polarized {
                        rho_b += phi[u] * sb[u];
                        if is_gga {
                            grb[0] += 2.0 * gx[u] * sb[u];
                            grb[1] += 2.0 * gy[u] * sb[u];
                            grb[2] += 2.0 * gz[u] * sb[u];
                        }
                    }
                }
                if !polarized {
                    rho_b = rho_a;
                    grb = gra;
                }

                let rho_tot = rho_a + rho_b;
                if rho_tot < 1.0e-16 {
                    continue;
                }

                let mut tau_a = 0.0;
                let mut tau_b = 0.0;
                if is_meta {
                    matvec(&pa_sub, &gx, &mut sax, m);
                    matvec(&pa_sub, &gy, &mut say, m);
                    matvec(&pa_sub, &gz, &mut saz, m);
                    for u in 0..m {
                        tau_a += 0.5 * (gx[u] * sax[u] + gy[u] * say[u] + gz[u] * saz[u]);
                    }
                    if polarized {
                        matvec(&pb_sub, &gx, &mut sbx, m);
                        matvec(&pb_sub, &gy, &mut sby, m);
                        matvec(&pb_sub, &gz, &mut sbz, m);
                        for u in 0..m {
                            tau_b += 0.5 * (gx[u] * sbx[u] + gy[u] * sby[u] + gz[u] * sbz[u]);
                        }
                    } else {
                        tau_b = tau_a;
                    }
                }

                let gamma_aa = gra[0] * gra[0] + gra[1] * gra[1] + gra[2] * gra[2];
                let gamma_ab = gra[0] * grb[0] + gra[1] * grb[1] + gra[2] * grb[2];
                let gamma_bb = grb[0] * grb[0] + grb[1] * grb[1] + grb[2] * grb[2];

                let xc = evaluate_xc_point_meta(
                    functional, rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b,
                );

                // 1) Basis center derivatives + grid translation on parent_atom
                let mut f_basis_sum = [0.0; 3];

                if is_gga {
                    let va_x = 2.0 * xc.v_gamma_aa * gra[0] + xc.v_gamma_ab * grb[0];
                    let va_y = 2.0 * xc.v_gamma_aa * gra[1] + xc.v_gamma_ab * grb[1];
                    let va_z = 2.0 * xc.v_gamma_aa * gra[2] + xc.v_gamma_ab * grb[2];
                    for u in 0..m {
                        vga[u] = va_x * gx[u] + va_y * gy[u] + va_z * gz[u];
                    }
                    matvec(&pa_sub, &vga, &mut ta, m);

                    if polarized {
                        let vb_x = 2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0];
                        let vb_y = 2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1];
                        let vb_z = 2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2];
                        for u in 0..m {
                            vgb[u] = vb_x * gx[u] + vb_y * gy[u] + vb_z * gz[u];
                        }
                        matvec(&pb_sub, &vgb, &mut tb, m);
                    }

                    let mut off = 0_usize;
                    for &s_idx in &active_shells {
                        let shell = &basis.shells[s_idx];
                        let atom = shell_atoms[s_idx];
                        let nf = shell.n_functions();
                        let mut f_atom_buf = [0.0; 3];
                        for u in off..(off + nf) {
                            let s_u = sa[u];
                            let c_u = xc.v_rho_alpha * s_u + ta[u];
                            let h_dot_x = va_x * hxx[u] + va_y * hxy[u] + va_z * hxz[u];
                            let h_dot_y = va_x * hxy[u] + va_y * hyy[u] + va_z * hyz[u];
                            let h_dot_z = va_x * hxz[u] + va_y * hyz[u] + va_z * hzz[u];
                            f_atom_buf[0] += c_u * gx[u] + s_u * h_dot_x;
                            f_atom_buf[1] += c_u * gy[u] + s_u * h_dot_y;
                            f_atom_buf[2] += c_u * gz[u] + s_u * h_dot_z;

                            if is_meta {
                                f_atom_buf[0] += 0.5
                                    * xc.v_tau_alpha
                                    * (hxx[u] * sax[u] + hxy[u] * say[u] + hxz[u] * saz[u]);
                                f_atom_buf[1] += 0.5
                                    * xc.v_tau_alpha
                                    * (hxy[u] * sax[u] + hyy[u] * say[u] + hyz[u] * saz[u]);
                                f_atom_buf[2] += 0.5
                                    * xc.v_tau_alpha
                                    * (hxz[u] * sax[u] + hyz[u] * say[u] + hzz[u] * saz[u]);
                            }

                            if polarized {
                                let s_b = sb[u];
                                let c_b = xc.v_rho_beta * s_b + tb[u];
                                let vb_x = 2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0];
                                let vb_y = 2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1];
                                let vb_z = 2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2];
                                let hb_x = vb_x * hxx[u] + vb_y * hxy[u] + vb_z * hxz[u];
                                let hb_y = vb_x * hxy[u] + vb_y * hyy[u] + vb_z * hyz[u];
                                let hb_z = vb_x * hxz[u] + vb_y * hyz[u] + vb_z * hzz[u];
                                f_atom_buf[0] += c_b * gx[u] + s_b * hb_x;
                                f_atom_buf[1] += c_b * gy[u] + s_b * hb_y;
                                f_atom_buf[2] += c_b * gz[u] + s_b * hb_z;
                                if is_meta {
                                    f_atom_buf[0] += 0.5
                                        * xc.v_tau_beta
                                        * (hxx[u] * sbx[u] + hxy[u] * sby[u] + hxz[u] * sbz[u]);
                                    f_atom_buf[1] += 0.5
                                        * xc.v_tau_beta
                                        * (hxy[u] * sbx[u] + hyy[u] * sby[u] + hyz[u] * sbz[u]);
                                    f_atom_buf[2] += 0.5
                                        * xc.v_tau_beta
                                        * (hxz[u] * sbx[u] + hyz[u] * sby[u] + hzz[u] * sbz[u]);
                                }
                            }
                        }
                        let factor = -2.0 * pt.weight * spin_scale;
                        for q in 0..3 {
                            let val = factor * f_atom_buf[q];
                            g_local[atom][q] += val;
                            f_basis_sum[q] += val;
                        }
                        off += nf;
                    }
                } else {
                    let mut off = 0_usize;
                    for &s_idx in &active_shells {
                        let shell = &basis.shells[s_idx];
                        let atom = shell_atoms[s_idx];
                        let nf = shell.n_functions();
                        let mut f_atom_buf = [0.0; 3];
                        for u in off..(off + nf) {
                            let mult = if polarized {
                                xc.v_rho_alpha * sa[u] + xc.v_rho_beta * sb[u]
                            } else {
                                xc.v_rho_alpha * sa[u]
                            };
                            f_atom_buf[0] += mult * gx[u];
                            f_atom_buf[1] += mult * gy[u];
                            f_atom_buf[2] += mult * gz[u];
                        }
                        let factor = -2.0 * pt.weight * spin_scale;
                        for q in 0..3 {
                            let val = factor * f_atom_buf[q];
                            g_local[atom][q] += val;
                            f_basis_sum[q] += val;
                        }
                        off += nf;
                    }
                }

                // Exact opposite reaction force on grid parent atom (due to r_g = R_parent + u_g)
                let parent = pt.parent_atom;
                g_local[parent][0] -= f_basis_sum[0];
                g_local[parent][1] -= f_basis_sum[1];
                g_local[parent][2] -= f_basis_sum[2];

                // 2) Analytical Becke grid weight derivatives: sum_g (dw_g / dR_A) * e_xc
                if n_atoms > 1 && (pt.weight * xc.e_xc).abs() > 1.0e-18 {
                    accumulate_becke_weight_grad(
                        pt.coords_bohr,
                        pt.weight,
                        parent,
                        xc.e_xc,
                        molecule,
                        &dists,
                        &dir_atoms,
                        &a_ij,
                        &mut r_atoms,
                        &mut e_atoms,
                        &mut p_cells,
                        &mut dln_p,
                        &mut sum_d,
                        &mut g_local,
                    );
                }
            }

            g_local
        })
        .reduce(
            || vec![[0.0; 3]; n_atoms],
            |mut a, b| {
                for i in 0..n_atoms {
                    a[i][0] += b[i][0];
                    a[i][1] += b[i][1];
                    a[i][2] += b[i][2];
                }
                a
            },
        )
}

#[allow(clippy::too_many_arguments)]
fn eval_ao_val_grad_hess(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    active_shells: &[usize],
    need_hess: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
    hxx_out: &mut [f64],
    hyy_out: &mut [f64],
    hzz_out: &mut [f64],
    hxy_out: &mut [f64],
    hxz_out: &mut [f64],
    hyz_out: &mut [f64],
) {
    let mut off = 0_usize;
    for &s_idx in active_shells {
        let shell = &basis.shells[s_idx];
        let nf = shell.n_functions();
        eval_shell_val_grad_hess(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            need_hess,
            &mut phi_out[off..off + nf],
            &mut gx_out[off..off + nf],
            &mut gy_out[off..off + nf],
            &mut gz_out[off..off + nf],
            &mut hxx_out[off..off + nf],
            &mut hyy_out[off..off + nf],
            &mut hzz_out[off..off + nf],
            &mut hxy_out[off..off + nf],
            &mut hxz_out[off..off + nf],
            &mut hyz_out[off..off + nf],
        );
        off += nf;
    }
}

#[inline]
fn poly_1d_012(u: f64, l: u8, two_a: f64, need_second: bool) -> (f64, f64, f64) {
    let f0 = u.powi(i32::from(l));
    let df1 = if l > 0 {
        f64::from(l) * u.powi(i32::from(l - 1))
    } else {
        0.0
    } - two_a * u * f0;
    let d2f = if need_second {
        let t1 = if l >= 2 {
            f64::from(l) * f64::from(l - 1) * u.powi(i32::from(l - 2))
        } else {
            0.0
        };
        let t2 = -two_a * f64::from(2 * u16::from(l) + 1) * f0;
        let t3 = two_a * two_a * u * u * f0;
        t1 + t2 + t3
    } else {
        0.0
    };
    (f0, df1, d2f)
}

#[allow(clippy::too_many_arguments)]
fn eval_shell_val_grad_hess(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    need_hess: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
    hxx_out: &mut [f64],
    hyy_out: &mut [f64],
    hzz_out: &mut [f64],
    hxy_out: &mut [f64],
    hxz_out: &mut [f64],
    hyz_out: &mut [f64],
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
    let mut c_hxx = vec![0.0; nc];
    let mut c_hyy = vec![0.0; nc];
    let mut c_hzz = vec![0.0; nc];
    let mut c_hxy = vec![0.0; nc];
    let mut c_hxz = vec![0.0; nc];
    let mut c_hyz = vec![0.0; nc];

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
            let (px, dpx, hpx) = poly_1d_012(dx, lx, two_a, need_hess);
            let (py, dpy, hpy) = poly_1d_012(dy, ly, two_a, need_hess);
            let (pz, dpz, hpz) = poly_1d_012(dz, lz, two_a, need_hess);
            c_val[ic] += w * px * py * pz;
            c_gx[ic] += w * dpx * py * pz;
            c_gy[ic] += w * px * dpy * pz;
            c_gz[ic] += w * px * py * dpz;
            if need_hess {
                c_hxx[ic] += w * hpx * py * pz;
                c_hyy[ic] += w * px * hpy * pz;
                c_hzz[ic] += w * px * py * hpz;
                c_hxy[ic] += w * dpx * dpy * pz;
                c_hxz[ic] += w * dpx * py * dpz;
                c_hyz[ic] += w * px * dpy * dpz;
            }
        }
    }

    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut v = 0.0;
            let (mut gx, mut gy, mut gz) = (0.0, 0.0, 0.0);
            let (mut xx, mut yy, mut zz, mut xy, mut xz, mut yz) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for j in 0..nc {
                let m = mat[i * nc + j];
                if m == 0.0 {
                    continue;
                }
                v += m * c_val[j];
                gx += m * c_gx[j];
                gy += m * c_gy[j];
                gz += m * c_gz[j];
                if need_hess {
                    xx += m * c_hxx[j];
                    yy += m * c_hyy[j];
                    zz += m * c_hzz[j];
                    xy += m * c_hxy[j];
                    xz += m * c_hxz[j];
                    yz += m * c_hyz[j];
                }
            }
            phi_out[i] = v;
            gx_out[i] = gx;
            gy_out[i] = gy;
            gz_out[i] = gz;
            if need_hess {
                hxx_out[i] = xx;
                hyy_out[i] = yy;
                hzz_out[i] = zz;
                hxy_out[i] = xy;
                hxz_out[i] = xz;
                hyz_out[i] = yz;
            }
        }
    } else {
        phi_out.copy_from_slice(&c_val);
        gx_out.copy_from_slice(&c_gx);
        gy_out.copy_from_slice(&c_gy);
        gz_out.copy_from_slice(&c_gz);
        if need_hess {
            hxx_out.copy_from_slice(&c_hxx);
            hyy_out.copy_from_slice(&c_hyy);
            hzz_out.copy_from_slice(&c_hzz);
            hxy_out.copy_from_slice(&c_hxy);
            hxz_out.copy_from_slice(&c_hxz);
            hyz_out.copy_from_slice(&c_hyz);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn accumulate_becke_weight_grad(
    pt: [f64; 3],
    pt_weight: f64,
    parent_atom: usize,
    e_xc: f64,
    molecule: &Molecule,
    dists: &[Vec<f64>],
    dir_atoms: &[Vec<[f64; 3]>],
    a_ij: &[Vec<f64>],
    r_atoms: &mut [f64],
    e_atoms: &mut [[f64; 3]],
    p_cells: &mut [f64],
    dln_p: &mut [[f64; 3]],
    sum_d: &mut [[f64; 3]],
    g_local: &mut [[f64; 3]],
) {
    let n = molecule.atoms.len();
    for (k, atom) in molecule.atoms.iter().enumerate() {
        let ux = pt[0] - atom.position_bohr.0[0];
        let uy = pt[1] - atom.position_bohr.0[1];
        let uz = pt[2] - atom.position_bohr.0[2];
        let r = (ux * ux + uy * uy + uz * uz).sqrt();
        r_atoms[k] = r;
        if r > 1.0e-14 {
            e_atoms[k] = [-ux / r, -uy / r, -uz / r];
        } else {
            e_atoms[k] = [0.0; 3];
        }
    }

    p_cells.fill(1.0);
    dln_p.fill([0.0; 3]);

    for i in 0..n {
        for j in (i + 1)..n {
            let rij = dists[i][j];
            if rij < 1.0e-14 {
                continue;
            }
            let inv_rij = 1.0 / rij;
            let mu = (r_atoms[i] - r_atoms[j]) * inv_rij;
            let nu = mu + a_ij[i][j] * (1.0 - mu * mu);

            // 3 Becke polynomial iterations and chain-rule derivative
            let mut f = nu;
            let mut df = 1.0;
            for _ in 0..3 {
                df *= 1.5 * (1.0 - f * f);
                f = 1.5 * f - 0.5 * f * f * f;
            }
            let s_ij = 0.5 * (1.0 - f);
            let s_ji = 0.5 * (1.0 + f);
            let ds_dnu = -0.5 * df;
            let dnu_dmu = 1.0 - 2.0 * a_ij[i][j] * mu;

            p_cells[i] *= s_ij;
            p_cells[j] *= s_ji;

            let dir = dir_atoms[i][j];
            let dmu_dri = [
                (e_atoms[i][0] - mu * dir[0]) * inv_rij,
                (e_atoms[i][1] - mu * dir[1]) * inv_rij,
                (e_atoms[i][2] - mu * dir[2]) * inv_rij,
            ];
            let dmu_drj = [
                (-e_atoms[j][0] + mu * dir[0]) * inv_rij,
                (-e_atoms[j][1] + mu * dir[1]) * inv_rij,
                (-e_atoms[j][2] + mu * dir[2]) * inv_rij,
            ];

            if s_ij > 1.0e-18 {
                let c_ij = (ds_dnu / s_ij) * dnu_dmu;
                for q in 0..3 {
                    dln_p[i * n + i][q] += c_ij * dmu_dri[q];
                    dln_p[i * n + j][q] += c_ij * dmu_drj[q];
                }
            }
            if s_ji > 1.0e-18 {
                let c_ji = (-ds_dnu / s_ji) * dnu_dmu;
                for q in 0..3 {
                    dln_p[j * n + i][q] += c_ji * dmu_dri[q];
                    dln_p[j * n + j][q] += c_ji * dmu_drj[q];
                }
            }
        }
    }

    let sum_p: f64 = p_cells.iter().sum();
    if sum_p <= 1.0e-30 {
        return;
    }

    sum_d.fill([0.0; 3]);
    for k in 0..n {
        let wk = p_cells[k] / sum_p;
        if wk <= 1.0e-18 {
            continue;
        }
        for a in 0..n {
            for q in 0..3 {
                sum_d[a][q] += wk * dln_p[k * n + a][q];
            }
        }
    }

    let scale = pt_weight * e_xc;
    let mut sum_fixed = [0.0; 3];
    for a in 0..n {
        for q in 0..3 {
            let dw_a = scale * (dln_p[parent_atom * n + a][q] - sum_d[a][q]);
            g_local[a][q] += dw_a;
            sum_fixed[q] += dw_a;
        }
    }
    // Grid point r_g translates with parent_atom
    g_local[parent_atom][0] -= sum_fixed[0];
    g_local[parent_atom][1] -= sum_fixed[1];
    g_local[parent_atom][2] -= sum_fixed[2];
}

#[inline]
fn matvec(a_row_major: &[f64], x: &[f64], y: &mut [f64], n: usize) {
    for r in 0..n {
        let row = &a_row_major[r * n..(r + 1) * n];
        let mut acc = 0.0;
        for c in 0..n {
            acc += row[c] * x[c];
        }
        y[r] = acc;
    }
}

fn to_row_major(m: &Matrix64) -> Vec<f64> {
    let (nr, nc) = (m.nrows(), m.ncols());
    let mut out = Vec::with_capacity(nr * nc);
    for r in 0..nr {
        for c in 0..nc {
            out.push(m.get(r, c));
        }
    }
    out
}
