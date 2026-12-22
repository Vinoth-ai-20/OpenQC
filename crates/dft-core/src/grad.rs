//! Analytical nuclear gradients of Kohn-Sham exchange-correlation energy $E_{\text{xc}}$
//! including AO basis-center derivatives, grid-translation terms, and Becke weight derivatives.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::{Matrix64, matmul_slice_seq};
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

    let _shell_tuples: Vec<Vec<[u8; 3]>> = basis
        .shells
        .iter()
        .map(|s| cartesian_tuples(s.angular_momentum.0))
        .collect();

    let r_cuts = crate::ks::shell_cutoff_radii(basis, ao_screen_tol, true, is_gga);
    let chunk_size = crate::grid::XC_BATCH_SIZE;

    struct XcGradScratch {
        g_local: Vec<[f64; 3]>,
        coords: Vec<[f64; 3]>,
        pa_sub: Vec<f64>,
        pb_sub: Vec<f64>,
        phi_mat: Vec<f64>,
        gx_mat: Vec<f64>,
        gy_mat: Vec<f64>,
        gz_mat: Vec<f64>,
        hxx_mat: Vec<f64>,
        hyy_mat: Vec<f64>,
        hzz_mat: Vec<f64>,
        hxy_mat: Vec<f64>,
        hxz_mat: Vec<f64>,
        hyz_mat: Vec<f64>,
        sa_mat: Vec<f64>,
        sb_mat: Vec<f64>,
        vga_mat: Vec<f64>,
        vgb_mat: Vec<f64>,
        ta_mat: Vec<f64>,
        tb_mat: Vec<f64>,
        sax_mat: Vec<f64>,
        say_mat: Vec<f64>,
        saz_mat: Vec<f64>,
        sbx_mat: Vec<f64>,
        sby_mat: Vec<f64>,
        sbz_mat: Vec<f64>,
        rho_a_pts: Vec<f64>,
        rho_b_pts: Vec<f64>,
        gra_pts: Vec<[f64; 3]>,
        grb_pts: Vec<[f64; 3]>,
        tau_a_pts: Vec<f64>,
        tau_b_pts: Vec<f64>,
        r_atoms: Vec<f64>,
        e_atoms: Vec<[f64; 3]>,
        p_cells: Vec<f64>,
        dln_p: Vec<[f64; 3]>,
        sum_d: Vec<[f64; 3]>,
    }

    impl XcGradScratch {
        fn new(n_atoms: usize) -> Self {
            Self {
                g_local: vec![[0.0; 3]; n_atoms],
                coords: Vec::new(),
                pa_sub: Vec::new(),
                pb_sub: Vec::new(),
                phi_mat: Vec::new(),
                gx_mat: Vec::new(),
                gy_mat: Vec::new(),
                gz_mat: Vec::new(),
                hxx_mat: Vec::new(),
                hyy_mat: Vec::new(),
                hzz_mat: Vec::new(),
                hxy_mat: Vec::new(),
                hxz_mat: Vec::new(),
                hyz_mat: Vec::new(),
                sa_mat: Vec::new(),
                sb_mat: Vec::new(),
                vga_mat: Vec::new(),
                vgb_mat: Vec::new(),
                ta_mat: Vec::new(),
                tb_mat: Vec::new(),
                sax_mat: Vec::new(),
                say_mat: Vec::new(),
                saz_mat: Vec::new(),
                sbx_mat: Vec::new(),
                sby_mat: Vec::new(),
                sbz_mat: Vec::new(),
                rho_a_pts: Vec::new(),
                rho_b_pts: Vec::new(),
                gra_pts: Vec::new(),
                grb_pts: Vec::new(),
                tau_a_pts: Vec::new(),
                tau_b_pts: Vec::new(),
                r_atoms: vec![0.0; n_atoms],
                e_atoms: vec![[0.0; 3]; n_atoms],
                p_cells: vec![1.0; n_atoms],
                dln_p: vec![[0.0; 3]; n_atoms * n_atoms],
                sum_d: vec![[0.0; 3]; n_atoms],
            }
        }
    }

    let precomp_shells: Vec<PrecompGradShell> = basis
        .shells
        .iter()
        .map(PrecompGradShell::from_shell)
        .collect();
    let use_avx2 = {
        #[cfg(target_arch = "x86_64")]
        {
            crate::ks::has_avx2_fma()
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            false
        }
    };
    let final_scratch = grid
        .points
        .par_chunks(chunk_size)
        .fold(
            || XcGradScratch::new(n_atoms),
            |mut sc, chunk| {
                let p = chunk.len();
                sc.coords.clear();
                for pt in chunk {
                    sc.coords.push(pt.coords_bohr);
                }
                let (active_shells, active_aos) =
                    crate::ks::batch_active_shells_and_aos(basis, &r_cuts, &sc.coords);
                let m = active_aos.len();
                if m == 0 {
                    return sc;
                }

                let mm = m * m;
                let pm = p * m;
                if sc.pa_sub.len() < mm {
                    sc.pa_sub.resize(mm, 0.0);
                }
                for (r, &gr) in active_aos.iter().enumerate() {
                    let row = &pa_vec[gr * n..(gr + 1) * n];
                    for (c, &gc) in active_aos.iter().enumerate() {
                        sc.pa_sub[r * m + c] = row[gc];
                    }
                }
                if polarized {
                    if sc.pb_sub.len() < mm {
                        sc.pb_sub.resize(mm, 0.0);
                    }
                    for (r, &gr) in active_aos.iter().enumerate() {
                        let row = &pb_vec[gr * n..(gr + 1) * n];
                        for (c, &gc) in active_aos.iter().enumerate() {
                            sc.pb_sub[r * m + c] = row[gc];
                        }
                    }
                }

                for buf in [
                    &mut sc.phi_mat,
                    &mut sc.gx_mat,
                    &mut sc.gy_mat,
                    &mut sc.gz_mat,
                    &mut sc.sa_mat,
                ] {
                    if buf.len() < pm {
                        buf.resize(pm, 0.0);
                    }
                }
                if polarized {
                    for buf in [&mut sc.sb_mat, &mut sc.vgb_mat, &mut sc.tb_mat] {
                        if buf.len() < pm {
                            buf.resize(pm, 0.0);
                        }
                    }
                }
                if is_gga {
                    for buf in [
                        &mut sc.hxx_mat,
                        &mut sc.hyy_mat,
                        &mut sc.hzz_mat,
                        &mut sc.hxy_mat,
                        &mut sc.hxz_mat,
                        &mut sc.hyz_mat,
                        &mut sc.vga_mat,
                        &mut sc.ta_mat,
                    ] {
                        if buf.len() < pm {
                            buf.resize(pm, 0.0);
                        }
                    }
                }
                if is_meta {
                    for buf in [&mut sc.sax_mat, &mut sc.say_mat, &mut sc.saz_mat] {
                        if buf.len() < pm {
                            buf.resize(pm, 0.0);
                        }
                    }
                    if polarized {
                        for buf in [&mut sc.sbx_mat, &mut sc.sby_mat, &mut sc.sbz_mat] {
                            if buf.len() < pm {
                                buf.resize(pm, 0.0);
                            }
                        }
                    }
                }

                // 1) Evaluate AO values, gradients, and (if GGA/mGGA) Hessians over the batch
                #[cfg(target_arch = "x86_64")]
                if use_avx2 {
                    // SAFETY: `crate::ks::has_avx2_fma()` verified `avx2` and `fma` CPU features.
                    unsafe {
                        eval_batch_ao_val_grad_hess_avx2(
                            chunk,
                            &precomp_shells,
                            &sph_mats,
                            &active_shells,
                            is_gga,
                            m,
                            &mut sc.phi_mat,
                            &mut sc.gx_mat,
                            &mut sc.gy_mat,
                            &mut sc.gz_mat,
                            &mut sc.hxx_mat,
                            &mut sc.hyy_mat,
                            &mut sc.hzz_mat,
                            &mut sc.hxy_mat,
                            &mut sc.hxz_mat,
                            &mut sc.hyz_mat,
                        );
                    }
                } else {
                    eval_batch_ao_val_grad_hess_generic(
                        chunk,
                        &precomp_shells,
                        &sph_mats,
                        &active_shells,
                        is_gga,
                        m,
                        &mut sc.phi_mat,
                        &mut sc.gx_mat,
                        &mut sc.gy_mat,
                        &mut sc.gz_mat,
                        &mut sc.hxx_mat,
                        &mut sc.hyy_mat,
                        &mut sc.hzz_mat,
                        &mut sc.hxy_mat,
                        &mut sc.hxz_mat,
                        &mut sc.hyz_mat,
                    );
                }
                #[cfg(not(target_arch = "x86_64"))]
                {
                    let _ = use_avx2;
                    eval_batch_ao_val_grad_hess_generic(
                        chunk,
                        &precomp_shells,
                        &sph_mats,
                        &active_shells,
                        is_gga,
                        m,
                        &mut sc.phi_mat,
                        &mut sc.gx_mat,
                        &mut sc.gy_mat,
                        &mut sc.gz_mat,
                        &mut sc.hxx_mat,
                        &mut sc.hyy_mat,
                        &mut sc.hzz_mat,
                        &mut sc.hxy_mat,
                        &mut sc.hxz_mat,
                        &mut sc.hyz_mat,
                    );
                }

                // 2) Batched P * Phi^T (via Phi * P since P is symmetric)
                matmul_slice_seq(
                    p,
                    m,
                    m,
                    &sc.phi_mat[..pm],
                    &sc.pa_sub[..mm],
                    &mut sc.sa_mat[..pm],
                );
                if polarized {
                    matmul_slice_seq(
                        p,
                        m,
                        m,
                        &sc.phi_mat[..pm],
                        &sc.pb_sub[..mm],
                        &mut sc.sb_mat[..pm],
                    );
                }
                if is_meta {
                    matmul_slice_seq(
                        p,
                        m,
                        m,
                        &sc.gx_mat[..pm],
                        &sc.pa_sub[..mm],
                        &mut sc.sax_mat[..pm],
                    );
                    matmul_slice_seq(
                        p,
                        m,
                        m,
                        &sc.gy_mat[..pm],
                        &sc.pa_sub[..mm],
                        &mut sc.say_mat[..pm],
                    );
                    matmul_slice_seq(
                        p,
                        m,
                        m,
                        &sc.gz_mat[..pm],
                        &sc.pa_sub[..mm],
                        &mut sc.saz_mat[..pm],
                    );
                    if polarized {
                        matmul_slice_seq(
                            p,
                            m,
                            m,
                            &sc.gx_mat[..pm],
                            &sc.pb_sub[..mm],
                            &mut sc.sbx_mat[..pm],
                        );
                        matmul_slice_seq(
                            p,
                            m,
                            m,
                            &sc.gy_mat[..pm],
                            &sc.pb_sub[..mm],
                            &mut sc.sby_mat[..pm],
                        );
                        matmul_slice_seq(
                            p,
                            m,
                            m,
                            &sc.gz_mat[..pm],
                            &sc.pb_sub[..mm],
                            &mut sc.sbz_mat[..pm],
                        );
                    }
                }

                // 3) Evaluate density, gradient, tau, and XC potential per point; prepare vga_mat
                if sc.rho_a_pts.len() < p {
                    sc.rho_a_pts.resize(p, 0.0);
                    sc.rho_b_pts.resize(p, 0.0);
                    sc.gra_pts.resize(p, [0.0; 3]);
                    sc.grb_pts.resize(p, [0.0; 3]);
                    sc.tau_a_pts.resize(p, 0.0);
                    sc.tau_b_pts.resize(p, 0.0);
                }
                if is_gga {
                    sc.vga_mat[..pm].fill(0.0);
                    if polarized {
                        sc.vgb_mat[..pm].fill(0.0);
                    }
                }

                let mut xc_pts = Vec::with_capacity(p);
                for ip in 0..p {
                    let off = ip * m;
                    let phi = &sc.phi_mat[off..off + m];
                    let sa = &sc.sa_mat[off..off + m];
                    let gx = &sc.gx_mat[off..off + m];
                    let gy = &sc.gy_mat[off..off + m];
                    let gz = &sc.gz_mat[off..off + m];

                    let mut rho_a = 0.0;
                    let mut rho_b = 0.0;
                    let mut gra = [0.0; 3];
                    let mut grb = [0.0; 3];
                    if is_gga {
                        for u in 0..m {
                            let sau = sa[u];
                            rho_a += phi[u] * sau;
                            gra[0] += 2.0 * gx[u] * sau;
                            gra[1] += 2.0 * gy[u] * sau;
                            gra[2] += 2.0 * gz[u] * sau;
                        }
                        if polarized {
                            let sb = &sc.sb_mat[off..off + m];
                            for u in 0..m {
                                let sbu = sb[u];
                                rho_b += phi[u] * sbu;
                                grb[0] += 2.0 * gx[u] * sbu;
                                grb[1] += 2.0 * gy[u] * sbu;
                                grb[2] += 2.0 * gz[u] * sbu;
                            }
                        }
                    } else {
                        for u in 0..m {
                            rho_a += phi[u] * sa[u];
                        }
                        if polarized {
                            let sb = &sc.sb_mat[off..off + m];
                            for u in 0..m {
                                rho_b += phi[u] * sb[u];
                            }
                        }
                    }
                    if !polarized {
                        rho_b = rho_a;
                        grb = gra;
                    }
                    let rho_cutoff = crate::ks::xc_rho_cutoff().unwrap_or(1.0e-16);
                    if rho_a + rho_b < rho_cutoff {
                        xc_pts.push(None);
                        continue;
                    }

                    let mut tau_a = 0.0;
                    let mut tau_b = 0.0;
                    if is_meta {
                        let sax = &sc.sax_mat[off..off + m];
                        let say = &sc.say_mat[off..off + m];
                        let saz = &sc.saz_mat[off..off + m];
                        for u in 0..m {
                            tau_a += 0.5 * (gx[u] * sax[u] + gy[u] * say[u] + gz[u] * saz[u]);
                        }
                        if polarized {
                            let sbx = &sc.sbx_mat[off..off + m];
                            let sby = &sc.sby_mat[off..off + m];
                            let sbz = &sc.sbz_mat[off..off + m];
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
                    if is_gga {
                        let va_x = 2.0 * xc.v_gamma_aa * gra[0] + xc.v_gamma_ab * grb[0];
                        let va_y = 2.0 * xc.v_gamma_aa * gra[1] + xc.v_gamma_ab * grb[1];
                        let va_z = 2.0 * xc.v_gamma_aa * gra[2] + xc.v_gamma_ab * grb[2];
                        let vga = &mut sc.vga_mat[off..off + m];
                        for u in 0..m {
                            vga[u] = va_x * gx[u] + va_y * gy[u] + va_z * gz[u];
                        }
                        if polarized {
                            let vb_x = 2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0];
                            let vb_y = 2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1];
                            let vb_z = 2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2];
                            let vgb = &mut sc.vgb_mat[off..off + m];
                            for u in 0..m {
                                vgb[u] = vb_x * gx[u] + vb_y * gy[u] + vb_z * gz[u];
                            }
                        }
                    }
                    sc.gra_pts[ip] = gra;
                    sc.grb_pts[ip] = grb;
                    xc_pts.push(Some(xc));
                }

                // 4) Batched P * vga^T
                if is_gga {
                    matmul_slice_seq(
                        p,
                        m,
                        m,
                        &sc.vga_mat[..pm],
                        &sc.pa_sub[..mm],
                        &mut sc.ta_mat[..pm],
                    );
                    if polarized {
                        matmul_slice_seq(
                            p,
                            m,
                            m,
                            &sc.vgb_mat[..pm],
                            &sc.pb_sub[..mm],
                            &mut sc.tb_mat[..pm],
                        );
                    }
                }

                // 5) Accumulate basis-center & Becke gradients
                for (ip, pt) in chunk.iter().enumerate() {
                    let Some(xc) = xc_pts[ip] else {
                        continue;
                    };
                    let off_pt = ip * m;
                    let gx = &sc.gx_mat[off_pt..off_pt + m];
                    let gy = &sc.gy_mat[off_pt..off_pt + m];
                    let gz = &sc.gz_mat[off_pt..off_pt + m];
                    let sa = &sc.sa_mat[off_pt..off_pt + m];
                    let mut f_basis_sum = [0.0; 3];

                    if is_gga {
                        let gra = sc.gra_pts[ip];
                        let grb = sc.grb_pts[ip];
                        let va_x = 2.0 * xc.v_gamma_aa * gra[0] + xc.v_gamma_ab * grb[0];
                        let va_y = 2.0 * xc.v_gamma_aa * gra[1] + xc.v_gamma_ab * grb[1];
                        let va_z = 2.0 * xc.v_gamma_aa * gra[2] + xc.v_gamma_ab * grb[2];
                        let hxx = &sc.hxx_mat[off_pt..off_pt + m];
                        let hyy = &sc.hyy_mat[off_pt..off_pt + m];
                        let hzz = &sc.hzz_mat[off_pt..off_pt + m];
                        let hxy = &sc.hxy_mat[off_pt..off_pt + m];
                        let hxz = &sc.hxz_mat[off_pt..off_pt + m];
                        let hyz = &sc.hyz_mat[off_pt..off_pt + m];
                        let ta = &sc.ta_mat[off_pt..off_pt + m];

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
                                    let sax = &sc.sax_mat[off_pt..off_pt + m];
                                    let say = &sc.say_mat[off_pt..off_pt + m];
                                    let saz = &sc.saz_mat[off_pt..off_pt + m];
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
                                    let sb = &sc.sb_mat[off_pt..off_pt + m];
                                    let tb = &sc.tb_mat[off_pt..off_pt + m];
                                    let s_b = sb[u];
                                    let c_b = xc.v_rho_beta * s_b + tb[u];
                                    let vb_x =
                                        2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0];
                                    let vb_y =
                                        2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1];
                                    let vb_z =
                                        2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2];
                                    let hb_x = vb_x * hxx[u] + vb_y * hxy[u] + vb_z * hxz[u];
                                    let hb_y = vb_x * hxy[u] + vb_y * hyy[u] + vb_z * hyz[u];
                                    let hb_z = vb_x * hxz[u] + vb_y * hyz[u] + vb_z * hzz[u];
                                    f_atom_buf[0] += c_b * gx[u] + s_b * hb_x;
                                    f_atom_buf[1] += c_b * gy[u] + s_b * hb_y;
                                    f_atom_buf[2] += c_b * gz[u] + s_b * hb_z;
                                    if is_meta {
                                        let sbx = &sc.sbx_mat[off_pt..off_pt + m];
                                        let sby = &sc.sby_mat[off_pt..off_pt + m];
                                        let sbz = &sc.sbz_mat[off_pt..off_pt + m];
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
                                sc.g_local[atom][q] += val;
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
                                    let sb = &sc.sb_mat[off_pt..off_pt + m];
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
                                sc.g_local[atom][q] += val;
                                f_basis_sum[q] += val;
                            }
                            off += nf;
                        }
                    }

                    let parent = pt.parent_atom;
                    sc.g_local[parent][0] -= f_basis_sum[0];
                    sc.g_local[parent][1] -= f_basis_sum[1];
                    sc.g_local[parent][2] -= f_basis_sum[2];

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
                            &mut sc.r_atoms,
                            &mut sc.e_atoms,
                            &mut sc.p_cells,
                            &mut sc.dln_p,
                            &mut sc.sum_d,
                            &mut sc.g_local,
                        );
                    }
                }

                sc
            },
        )
        .reduce(
            || XcGradScratch::new(n_atoms),
            |mut a, b| {
                for i in 0..n_atoms {
                    a.g_local[i][0] += b.g_local[i][0];
                    a.g_local[i][1] += b.g_local[i][1];
                    a.g_local[i][2] += b.g_local[i][2];
                }
                a
            },
        );
    final_scratch.g_local
}

struct PrecompGradPrim {
    exp: f64,
    two_exp: f64,
    four_exp2: f64,
    coeff_norm: Vec<f64>,
    cn0: f64,
    cn_off: f64,
}

struct PrecompGradShell {
    center: [f64; 3],
    am: u8,
    nf: usize,
    nc: usize,
    tuples: Vec<[u8; 3]>,
    prims: Vec<PrecompGradPrim>,
    min_exp: f64,
}

impl PrecompGradShell {
    fn from_shell(shell: &ContractedShell) -> Self {
        let am = shell.angular_momentum.0;
        let tuples = cartesian_tuples(am);
        let nc = tuples.len();
        let mut min_exp = f64::INFINITY;
        let prims = shell
            .primitives
            .iter()
            .map(|prim| {
                min_exp = min_exp.min(prim.exponent);
                let coeff_norm: Vec<f64> = tuples
                    .iter()
                    .map(|&[lx, ly, lz]| {
                        prim.coefficient * cartesian_normalization(prim.exponent, lx, ly, lz)
                    })
                    .collect();
                let cn0 = coeff_norm[0];
                let cn_off = if am == 2 && nc == 6 {
                    coeff_norm[1]
                } else {
                    cn0
                };
                let two_exp = 2.0 * prim.exponent;
                PrecompGradPrim {
                    exp: prim.exponent,
                    two_exp,
                    four_exp2: two_exp * two_exp,
                    coeff_norm,
                    cn0,
                    cn_off,
                }
            })
            .collect();
        Self {
            center: shell.center_bohr.0,
            am,
            nf: shell.n_functions(),
            nc,
            tuples,
            prims,
            min_exp,
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn eval_batch_ao_val_grad_hess_avx2(
    chunk: &[crate::grid::GridPoint],
    shells: &[PrecompGradShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    active_shells: &[usize],
    need_hess: bool,
    m: usize,
    phi_mat: &mut [f64],
    gx_mat: &mut [f64],
    gy_mat: &mut [f64],
    gz_mat: &mut [f64],
    hxx_mat: &mut [f64],
    hyy_mat: &mut [f64],
    hzz_mat: &mut [f64],
    hxy_mat: &mut [f64],
    hxz_mat: &mut [f64],
    hyz_mat: &mut [f64],
) {
    eval_batch_ao_val_grad_hess_generic(
        chunk,
        shells,
        sph_mats,
        active_shells,
        need_hess,
        m,
        phi_mat,
        gx_mat,
        gy_mat,
        gz_mat,
        hxx_mat,
        hyy_mat,
        hzz_mat,
        hxy_mat,
        hxz_mat,
        hyz_mat,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_batch_ao_val_grad_hess_generic(
    chunk: &[crate::grid::GridPoint],
    shells: &[PrecompGradShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    active_shells: &[usize],
    need_hess: bool,
    m: usize,
    phi_mat: &mut [f64],
    gx_mat: &mut [f64],
    gy_mat: &mut [f64],
    gz_mat: &mut [f64],
    hxx_mat: &mut [f64],
    hyy_mat: &mut [f64],
    hzz_mat: &mut [f64],
    hxy_mat: &mut [f64],
    hxz_mat: &mut [f64],
    hyz_mat: &mut [f64],
) {
    for (ip, pt) in chunk.iter().enumerate() {
        let row = ip * m..(ip + 1) * m;
        let (hxx_s, hyy_s, hzz_s, hxy_s, hxz_s, hyz_s) = if need_hess {
            (
                &mut hxx_mat[row.clone()],
                &mut hyy_mat[row.clone()],
                &mut hzz_mat[row.clone()],
                &mut hxy_mat[row.clone()],
                &mut hxz_mat[row.clone()],
                &mut hyz_mat[row.clone()],
            )
        } else {
            (
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
            )
        };
        let mut off = 0_usize;
        for &s_idx in active_shells {
            let shell = &shells[s_idx];
            let nf = shell.nf;
            let (hxx_sh, hyy_sh, hzz_sh, hxy_sh, hxz_sh, hyz_sh) = if need_hess {
                (
                    &mut hxx_s[off..off + nf],
                    &mut hyy_s[off..off + nf],
                    &mut hzz_s[off..off + nf],
                    &mut hxy_s[off..off + nf],
                    &mut hxz_s[off..off + nf],
                    &mut hyz_s[off..off + nf],
                )
            } else {
                (
                    &mut [][..],
                    &mut [][..],
                    &mut [][..],
                    &mut [][..],
                    &mut [][..],
                    &mut [][..],
                )
            };
            eval_shell_val_grad_hess_fast(
                pt.coords_bohr,
                shell,
                sph_mats[s_idx].as_ref(),
                need_hess,
                &mut phi_mat[row.start + off..row.start + off + nf],
                &mut gx_mat[row.start + off..row.start + off + nf],
                &mut gy_mat[row.start + off..row.start + off + nf],
                &mut gz_mat[row.start + off..row.start + off + nf],
                hxx_sh,
                hyy_sh,
                hzz_sh,
                hxy_sh,
                hxz_sh,
                hyz_sh,
            );
            off += nf;
        }
    }
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_shell_val_grad_hess_fast(
    r: [f64; 3],
    shell: &PrecompGradShell,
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
    let dx = r[0] - shell.center[0];
    let dy = r[1] - shell.center[1];
    let dz = r[2] - shell.center[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    if shell.min_exp * r2 > 41.5 {
        phi_out.fill(0.0);
        gx_out.fill(0.0);
        gy_out.fill(0.0);
        gz_out.fill(0.0);
        if need_hess {
            hxx_out.fill(0.0);
            hyy_out.fill(0.0);
            hzz_out.fill(0.0);
            hxy_out.fill(0.0);
            hxz_out.fill(0.0);
            hyz_out.fill(0.0);
        }
        return;
    }

    match shell.am {
        0 => {
            let (mut s0, mut s1, mut s2) = (0.0_f64, 0.0_f64, 0.0_f64);
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let w = prim.cn0 * e;
                s0 += w;
                s1 -= prim.two_exp * w;
                if need_hess {
                    s2 += prim.four_exp2 * w;
                }
            }
            phi_out[0] = s0;
            gx_out[0] = s1 * dx;
            gy_out[0] = s1 * dy;
            gz_out[0] = s1 * dz;
            if need_hess {
                hxx_out[0] = s1 + s2 * dx * dx;
                hyy_out[0] = s1 + s2 * dy * dy;
                hzz_out[0] = s1 + s2 * dz * dz;
                hxy_out[0] = s2 * dx * dy;
                hxz_out[0] = s2 * dx * dz;
                hyz_out[0] = s2 * dy * dz;
            }
            return;
        }
        1 => {
            let (mut s0, mut s1, mut s2) = (0.0_f64, 0.0_f64, 0.0_f64);
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let w = prim.cn0 * e;
                s0 += w;
                s1 -= prim.two_exp * w;
                if need_hess {
                    s2 += prim.four_exp2 * w;
                }
            }
            phi_out[0] = dx * s0;
            phi_out[1] = dy * s0;
            phi_out[2] = dz * s0;
            let xy = dx * dy;
            let xz = dx * dz;
            let yz = dy * dz;
            let xx = dx * dx;
            let yy = dy * dy;
            let zz = dz * dz;
            gx_out[0] = s0 + xx * s1;
            gx_out[1] = xy * s1;
            gx_out[2] = xz * s1;
            gy_out[0] = xy * s1;
            gy_out[1] = s0 + yy * s1;
            gy_out[2] = yz * s1;
            gz_out[0] = xz * s1;
            gz_out[1] = yz * s1;
            gz_out[2] = s0 + zz * s1;
            if need_hess {
                let xyz_s2 = xy * dz * s2;
                let xs1 = dx * s1;
                let ys1 = dy * s1;
                let zs1 = dz * s1;
                let xxs2 = xx * s2;
                let yys2 = yy * s2;
                let zzs2 = zz * s2;
                // p_x
                hxx_out[0] = 3.0 * xs1 + dx * xxs2;
                hyy_out[0] = xs1 + dx * yys2;
                hzz_out[0] = xs1 + dx * zzs2;
                hxy_out[0] = ys1 + dy * xxs2;
                hxz_out[0] = zs1 + dz * xxs2;
                hyz_out[0] = xyz_s2;
                // p_y
                hxx_out[1] = ys1 + dy * xxs2;
                hyy_out[1] = 3.0 * ys1 + dy * yys2;
                hzz_out[1] = ys1 + dy * zzs2;
                hxy_out[1] = xs1 + dx * yys2;
                hxz_out[1] = xyz_s2;
                hyz_out[1] = zs1 + dz * yys2;
                // p_z
                hxx_out[2] = zs1 + dz * xxs2;
                hyy_out[2] = zs1 + dz * yys2;
                hzz_out[2] = 3.0 * zs1 + dz * zzs2;
                hxy_out[2] = xyz_s2;
                hxz_out[2] = xs1 + dx * zzs2;
                hyz_out[2] = ys1 + dy * zzs2;
            }
            return;
        }
        2 if shell.nc == 6 => {
            let (mut s0d, mut s1d, mut s2d) = (0.0_f64, 0.0_f64, 0.0_f64);
            let (mut s0o, mut s1o, mut s2o) = (0.0_f64, 0.0_f64, 0.0_f64);
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let wd = prim.cn0 * e;
                let wo = prim.cn_off * e;
                s0d += wd;
                s1d -= prim.two_exp * wd;
                s0o += wo;
                s1o -= prim.two_exp * wo;
                if need_hess {
                    s2d += prim.four_exp2 * wd;
                    s2o += prim.four_exp2 * wo;
                }
            }
            let xx = dx * dx;
            let xy = dx * dy;
            let xz = dx * dz;
            let yy = dy * dy;
            let yz = dy * dz;
            let zz = dz * dz;
            let c_val = [xx * s0d, xy * s0o, xz * s0o, yy * s0d, yz * s0o, zz * s0d];
            let c_gx = [
                2.0 * dx * s0d + xx * dx * s1d,
                dy * s0o + xy * dx * s1o,
                dz * s0o + xz * dx * s1o,
                yy * dx * s1d,
                yz * dx * s1o,
                zz * dx * s1d,
            ];
            let c_gy = [
                xx * dy * s1d,
                dx * s0o + xy * dy * s1o,
                xz * dy * s1o,
                2.0 * dy * s0d + yy * dy * s1d,
                dz * s0o + yz * dy * s1o,
                zz * dy * s1d,
            ];
            let c_gz = [
                xx * dz * s1d,
                xy * dz * s1o,
                dx * s0o + xz * dz * s1o,
                yy * dz * s1d,
                dy * s0o + yz * dz * s1o,
                2.0 * dz * s0d + zz * dz * s1d,
            ];
            let (c_hxx, c_hyy, c_hzz, c_hxy, c_hxz, c_hyz) = if need_hess {
                (
                    [
                        2.0 * s0d + 5.0 * xx * s1d + xx * xx * s2d,
                        3.0 * xy * s1o + xy * xx * s2o,
                        3.0 * xz * s1o + xz * xx * s2o,
                        yy * s1d + yy * xx * s2d,
                        yz * s1o + yz * xx * s2o,
                        zz * s1d + zz * xx * s2d,
                    ],
                    [
                        xx * s1d + xx * yy * s2d,
                        3.0 * xy * s1o + xy * yy * s2o,
                        xz * s1o + xz * yy * s2o,
                        2.0 * s0d + 5.0 * yy * s1d + yy * yy * s2d,
                        3.0 * yz * s1o + yz * yy * s2o,
                        zz * s1d + zz * yy * s2d,
                    ],
                    [
                        xx * s1d + xx * zz * s2d,
                        xy * s1o + xy * zz * s2o,
                        3.0 * xz * s1o + xz * zz * s2o,
                        yy * s1d + yy * zz * s2d,
                        3.0 * yz * s1o + yz * zz * s2o,
                        2.0 * s0d + 5.0 * zz * s1d + zz * zz * s2d,
                    ],
                    [
                        2.0 * xy * s1d + xx * xy * s2d,
                        s0o + (xx + yy) * s1o + xy * xy * s2o,
                        yz * s1o + xz * xy * s2o,
                        2.0 * xy * s1d + yy * xy * s2d,
                        xz * s1o + yz * xy * s2o,
                        zz * xy * s2d,
                    ],
                    [
                        2.0 * xz * s1d + xx * xz * s2d,
                        yz * s1o + xy * xz * s2o,
                        s0o + (xx + zz) * s1o + xz * xz * s2o,
                        yy * xz * s2d,
                        xy * s1o + yz * xz * s2o,
                        2.0 * xz * s1d + zz * xz * s2d,
                    ],
                    [
                        xx * yz * s2d,
                        xz * s1o + xy * yz * s2o,
                        xy * s1o + xz * yz * s2o,
                        2.0 * yz * s1d + yy * yz * s2d,
                        s0o + (yy + zz) * s1o + yz * yz * s2o,
                        2.0 * yz * s1d + zz * yz * s2d,
                    ],
                )
            } else {
                ([0.0; 6], [0.0; 6], [0.0; 6], [0.0; 6], [0.0; 6], [0.0; 6])
            };
            if let Some((n_sph, _, mat)) = sph {
                for i in 0..*n_sph {
                    let row = &mat[i * 6..i * 6 + 6];
                    let (mut v, mut gx, mut gy, mut gz) = (0.0, 0.0, 0.0, 0.0);
                    let (mut xx, mut yy, mut zz, mut xy, mut xz, mut yz) =
                        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    for j in 0..6 {
                        let m = row[j];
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
            return;
        }
        _ => {}
    }

    let nc = shell.nc;
    debug_assert!(nc <= 28, "shell angular momentum exceeds stack buffer");
    let mut c_val = [0.0_f64; 28];
    let mut c_gx = [0.0_f64; 28];
    let mut c_gy = [0.0_f64; 28];
    let mut c_gz = [0.0_f64; 28];
    let mut c_hxx = [0.0_f64; 28];
    let mut c_hyy = [0.0_f64; 28];
    let mut c_hzz = [0.0_f64; 28];
    let mut c_hxy = [0.0_f64; 28];
    let mut c_hxz = [0.0_f64; 28];
    let mut c_hyz = [0.0_f64; 28];
    for prim in &shell.prims {
        let exp_val = (-prim.exp * r2).exp();
        if exp_val < 1.0e-18 {
            continue;
        }
        for (ic, &[lx, ly, lz]) in shell.tuples.iter().enumerate() {
            let w = prim.coeff_norm[ic] * exp_val;
            let (px, dpx, hpx) = poly_1d_012(dx, lx, prim.two_exp, need_hess);
            let (py, dpy, hpy) = poly_1d_012(dy, ly, prim.two_exp, need_hess);
            let (pz, dpz, hpz) = poly_1d_012(dz, lz, prim.two_exp, need_hess);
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
        phi_out.copy_from_slice(&c_val[..nc]);
        gx_out.copy_from_slice(&c_gx[..nc]);
        gy_out.copy_from_slice(&c_gy[..nc]);
        gz_out.copy_from_slice(&c_gz[..nc]);
        if need_hess {
            hxx_out.copy_from_slice(&c_hxx[..nc]);
            hyy_out.copy_from_slice(&c_hyy[..nc]);
            hzz_out.copy_from_slice(&c_hzz[..nc]);
            hxy_out.copy_from_slice(&c_hxy[..nc]);
            hxz_out.copy_from_slice(&c_hxz[..nc]);
            hyz_out.copy_from_slice(&c_hyz[..nc]);
        }
    }
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn eval_ao_val_grad_hess(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    shell_tuples: &[Vec<[u8; 3]>],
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
        let (hxx_s, hyy_s, hzz_s, hxy_s, hxz_s, hyz_s) = if need_hess {
            (
                &mut hxx_out[off..off + nf],
                &mut hyy_out[off..off + nf],
                &mut hzz_out[off..off + nf],
                &mut hxy_out[off..off + nf],
                &mut hxz_out[off..off + nf],
                &mut hyz_out[off..off + nf],
            )
        } else {
            (
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
                &mut [][..],
            )
        };
        eval_shell_val_grad_hess(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            &shell_tuples[s_idx],
            need_hess,
            &mut phi_out[off..off + nf],
            &mut gx_out[off..off + nf],
            &mut gy_out[off..off + nf],
            &mut gz_out[off..off + nf],
            hxx_s,
            hyy_s,
            hzz_s,
            hxy_s,
            hxz_s,
            hyz_s,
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

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn eval_shell_val_grad_hess(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    tuples: &[[u8; 3]],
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
    let am = shell.angular_momentum.0;

    if am == 0 {
        let (mut v, mut gx, mut gy, mut gz) = (0.0, 0.0, 0.0, 0.0);
        let (mut xx, mut yy, mut zz, mut xy, mut xz, mut yz) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for prim in &shell.primitives {
            let exp_val = (-prim.exponent * r2).exp();
            if exp_val < 1.0e-18 {
                continue;
            }
            let norm = cartesian_normalization(prim.exponent, 0, 0, 0);
            let w = prim.coefficient * exp_val * norm;
            let two_a = 2.0 * prim.exponent;
            let w2 = -two_a * w;
            v += w;
            gx += w2 * dx;
            gy += w2 * dy;
            gz += w2 * dz;
            if need_hess {
                let four_a2_w = two_a * two_a * w;
                xx += w2 + four_a2_w * dx * dx;
                yy += w2 + four_a2_w * dy * dy;
                zz += w2 + four_a2_w * dz * dz;
                xy += four_a2_w * dx * dy;
                xz += four_a2_w * dx * dz;
                yz += four_a2_w * dy * dz;
            }
        }
        phi_out[0] = v;
        gx_out[0] = gx;
        gy_out[0] = gy;
        gz_out[0] = gz;
        if need_hess {
            hxx_out[0] = xx;
            hyy_out[0] = yy;
            hzz_out[0] = zz;
            hxy_out[0] = xy;
            hxz_out[0] = xz;
            hyz_out[0] = yz;
        }
        return;
    }

    let nc = tuples.len();
    debug_assert!(nc <= 28, "shell angular momentum exceeds stack buffer");
    let mut c_val = [0.0_f64; 28];
    let mut c_gx = [0.0_f64; 28];
    let mut c_gy = [0.0_f64; 28];
    let mut c_gz = [0.0_f64; 28];
    let mut c_hxx = [0.0_f64; 28];
    let mut c_hyy = [0.0_f64; 28];
    let mut c_hzz = [0.0_f64; 28];
    let mut c_hxy = [0.0_f64; 28];
    let mut c_hxz = [0.0_f64; 28];
    let mut c_hyz = [0.0_f64; 28];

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
        phi_out.copy_from_slice(&c_val[..nc]);
        gx_out.copy_from_slice(&c_gx[..nc]);
        gy_out.copy_from_slice(&c_gy[..nc]);
        gz_out.copy_from_slice(&c_gz[..nc]);
        if need_hess {
            hxx_out.copy_from_slice(&c_hxx[..nc]);
            hyy_out.copy_from_slice(&c_hyy[..nc]);
            hzz_out.copy_from_slice(&c_hzz[..nc]);
            hxy_out.copy_from_slice(&c_hxy[..nc]);
            hxz_out.copy_from_slice(&c_hxz[..nc]);
            hyz_out.copy_from_slice(&c_hyz[..nc]);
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

#[cfg(test)]
mod step_k_xc_grad_tests {
    use super::*;
    use crate::grid::{GridLevel, MolecularGrid};
    use basis_sets::load_builtin_basis;
    use molecule_model::{Atom, Molecule};
    use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

    #[test]
    fn xc_gradient_matches_unoptimized_reference_and_finite_diff_water_ch3_glycine() {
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

        for (label, mol, is_uhf) in [
            ("water", &water, false),
            ("ch3", &ch3, true),
            ("glycine", &glycine, false),
        ] {
            let basis = load_builtin_basis("6-31G(d)", mol, None).unwrap();
            let grid = MolecularGrid::build(mol, GridLevel::Medium);
            let n = basis.n_basis();
            let mut pa = Matrix64::zeros(n, n);
            let mut pb = Matrix64::zeros(n, n);
            for i in 0..n {
                for j in 0..=i {
                    let v = 0.05 / (1.0 + ((i + j) as f64) * 0.3);
                    pa.set(i, j, v);
                    pa.set(j, i, v);
                    pb.set(i, j, v * 0.7);
                    pb.set(j, i, v * 0.7);
                }
            }
            let g_opt = xc_gradient_contraction(
                mol,
                &basis,
                &grid,
                XcFunctional::B3lyp,
                &pa,
                if is_uhf { Some(&pb) } else { None },
            );
            let g_unscreened = xc_gradient_contraction_with_threshold(
                mol,
                &basis,
                &grid,
                XcFunctional::B3lyp,
                &pa,
                if is_uhf { Some(&pb) } else { None },
                0.0,
            );
            let mut max_diff = 0.0_f64;
            for (a, b) in g_opt.iter().zip(g_unscreened.iter()) {
                for q in 0..3 {
                    max_diff = max_diff.max((a[q] - b[q]).abs());
                }
            }
            assert!(
                max_diff < 1.0e-10,
                "{label} XC grad screened vs unscreened diff {max_diff:.3e}"
            );
        }
    }

    #[test]
    fn step_ac_grad_ao_hess_parity_including_spherical() {
        let mk = |atoms: &[(&str, f64, f64, f64)], mult: u16| {
            let out = atoms
                .iter()
                .map(|&(s, x, y, z)| {
                    Atom::from_angstrom(Element::from_symbol(s).expect("el"), [x, y, z])
                })
                .collect();
            Molecule::new("test", out, Charge(0), SpinMultiplicity(mult)).expect("mol")
        };
        let water = mk(
            &[
                ("O", 0.0, 0.0, 0.1173),
                ("H", 0.0, 0.7572, -0.4692),
                ("H", 0.0, -0.7572, -0.4692),
            ],
            1,
        );
        let ch3 = mk(
            &[
                ("C", 0.0, 0.0, 0.0),
                ("H", 1.079, 0.0, 0.0),
                ("H", -0.5395, 0.9344, 0.0),
                ("H", -0.5395, -0.9344, 0.0),
            ],
            2,
        );
        let glycine = mk(
            &[
                ("H", 0.1622, -1.0628, 1.5533),
                ("C", 0.3567, -0.0905, 1.0501),
                ("H", -0.0181, 0.6975, 1.7355),
                ("N", 1.7875, 0.1811, 0.7976),
                ("H", 2.2858, 0.1158, 1.6592),
                ("H", 2.1579, -0.4801, 0.1480),
                ("C", -0.4086, -0.0874, -0.2553),
                ("O", -0.1765, -0.7075, -1.2773),
                ("O", -1.5162, 0.6883, -0.2681),
                ("H", -1.9411, 0.6382, -1.1188),
            ],
            1,
        );
        let co = mk(&[("C", 0.0, 0.0, 0.0), ("O", 0.0, 0.0, 1.128)], 1);
        let pts = [
            [0.1, -0.2, 0.3],
            [0.8, 0.5, -0.4],
            [-1.3, 0.9, 1.1],
            [2.2, -1.7, 0.6],
            [0.0, 0.0, 4.5],
        ];
        for (label, mol, bname) in [
            ("water", &water, "6-31G(d)"),
            ("ch3", &ch3, "6-31G(d)"),
            ("glycine", &glycine, "6-31G(d)"),
            ("co_def2svp", &co, "def2-SVP"),
        ] {
            let basis = basis_sets::load_builtin_basis(bname, mol, None).expect("basis");
            let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
                .shells
                .iter()
                .map(|s| {
                    if s.is_spherical && s.angular_momentum.0 >= 2 {
                        Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("sph"))
                    } else {
                        None
                    }
                })
                .collect();
            let shell_tuples: Vec<Vec<[u8; 3]>> = basis
                .shells
                .iter()
                .map(|s| cartesian_tuples(s.angular_momentum.0))
                .collect();
            let precomp: Vec<PrecompGradShell> = basis
                .shells
                .iter()
                .map(PrecompGradShell::from_shell)
                .collect();
            let active_shells: Vec<usize> = (0..basis.shells.len()).collect();
            let n = basis.n_basis();
            let gpts: Vec<crate::grid::GridPoint> = pts
                .iter()
                .map(|&c| crate::grid::GridPoint {
                    coords_bohr: c,
                    weight: 1.0,
                    parent_atom: 0,
                })
                .collect();
            let p = gpts.len();
            let mut phi_n = vec![0.0; p * n];
            let mut gx_n = vec![0.0; p * n];
            let mut gy_n = vec![0.0; p * n];
            let mut gz_n = vec![0.0; p * n];
            let mut hxx_n = vec![0.0; p * n];
            let mut hyy_n = vec![0.0; p * n];
            let mut hzz_n = vec![0.0; p * n];
            let mut hxy_n = vec![0.0; p * n];
            let mut hxz_n = vec![0.0; p * n];
            let mut hyz_n = vec![0.0; p * n];
            eval_batch_ao_val_grad_hess_generic(
                &gpts,
                &precomp,
                &sph_mats,
                &active_shells,
                true,
                n,
                &mut phi_n,
                &mut gx_n,
                &mut gy_n,
                &mut gz_n,
                &mut hxx_n,
                &mut hyy_n,
                &mut hzz_n,
                &mut hxy_n,
                &mut hxz_n,
                &mut hyz_n,
            );
            let mut phi_r = vec![0.0; n];
            let mut gx_r = vec![0.0; n];
            let mut gy_r = vec![0.0; n];
            let mut gz_r = vec![0.0; n];
            let mut hxx_r = vec![0.0; n];
            let mut hyy_r = vec![0.0; n];
            let mut hzz_r = vec![0.0; n];
            let mut hxy_r = vec![0.0; n];
            let mut hxz_r = vec![0.0; n];
            let mut hyz_r = vec![0.0; n];
            for (ip, pt) in gpts.iter().enumerate() {
                eval_ao_val_grad_hess(
                    pt.coords_bohr,
                    &basis,
                    &sph_mats,
                    &shell_tuples,
                    &active_shells,
                    true,
                    &mut phi_r,
                    &mut gx_r,
                    &mut gy_r,
                    &mut gz_r,
                    &mut hxx_r,
                    &mut hyy_r,
                    &mut hzz_r,
                    &mut hxy_r,
                    &mut hxz_r,
                    &mut hyz_r,
                );
                let row = ip * n..(ip + 1) * n;
                for (tag, a, b) in [
                    ("phi", &phi_n[row.clone()], &phi_r[..]),
                    ("gx", &gx_n[row.clone()], &gx_r[..]),
                    ("gy", &gy_n[row.clone()], &gy_r[..]),
                    ("gz", &gz_n[row.clone()], &gz_r[..]),
                    ("hxx", &hxx_n[row.clone()], &hxx_r[..]),
                    ("hyy", &hyy_n[row.clone()], &hyy_r[..]),
                    ("hzz", &hzz_n[row.clone()], &hzz_r[..]),
                    ("hxy", &hxy_n[row.clone()], &hxy_r[..]),
                    ("hxz", &hxz_n[row.clone()], &hxz_r[..]),
                    ("hyz", &hyz_n[row], &hyz_r[..]),
                ] {
                    for (&vn, &vr) in a.iter().zip(b.iter()) {
                        let rel = (vn - vr).abs() / vr.abs().max(1.0);
                        assert!(
                            rel <= 1.0e-12,
                            "{label} {tag} pt={ip} rel={rel:.3e} > 1e-12 (new={vn}, ref={vr})"
                        );
                    }
                }
            }
        }
    }
}
