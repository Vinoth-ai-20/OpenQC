//! Pure-Rust Type-1 (local) and Type-2 (semi-local angular-projected) Effective Core Potential
//! integrals and exact analytical nuclear derivatives.
//!
//! Uses Rayleigh partial-wave expansion with scaled modified spherical Bessel functions
//! $\tilde{i}_\lambda(x) = e^{-x} i_\lambda(x)$, exact angular harmonic projection on a
//! 16×36 Gauss-Legendre×azimuthal unit sphere (exact through total polynomial degree 31),
//! and saddle-point-localized 48-point Gauss-Legendre radial quadrature.

use std::f64::consts::{PI, SQRT_2};
use std::sync::OnceLock;

use basis_sets::{AtomicEcp, BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use quantum_types::Result;
use rayon::prelude::*;

use crate::spherical::cartesian_to_spherical_matrix;

const MAX_ANG_L: usize = 10;

struct EcpQuadTables {
    pts_u: Vec<[f64; 3]>,
    pts_w: Vec<f64>,
    /// `sph_grid[(l, m + l)][g]` = $S_{lm}(\hat{\mathbf{u}}_g)$ orthonormal on $S^2$.
    sph_grid: Vec<Vec<Vec<f64>>>,
    rad_x: Vec<f64>,
    rad_w: Vec<f64>,
}

fn build_tables(n_theta: usize, n_phi: usize, n_rad: usize) -> EcpQuadTables {
    let (gt, gw) = gauss_legendre(n_theta);
    let dphi = 2.0 * PI / (n_phi as f64);
    let mut pts_u = Vec::with_capacity(n_theta * n_phi);
    let mut pts_w = Vec::with_capacity(n_theta * n_phi);
    for (&t, &wt) in gt.iter().zip(gw.iter()) {
        let st = (1.0 - t * t).max(0.0).sqrt();
        for j in 0..n_phi {
            let ph = (j as f64) * dphi;
            pts_u.push([st * ph.cos(), st * ph.sin(), t]);
            pts_w.push(wt * dphi);
        }
    }

    let n_pts = pts_u.len();
    let mut sph_grid: Vec<Vec<Vec<f64>>> = (0..=MAX_ANG_L)
        .map(|l| vec![vec![0.0; n_pts]; 2 * l + 1])
        .collect();
    for (g, &u) in pts_u.iter().enumerate() {
        let vals = real_sph_values(MAX_ANG_L, u);
        for l in 0..=MAX_ANG_L {
            for m_idx in 0..(2 * l + 1) {
                sph_grid[l][m_idx][g] = vals[l][m_idx];
            }
        }
    }

    let (rad_x, rad_w) = gauss_legendre(n_rad);
    EcpQuadTables {
        pts_u,
        pts_w,
        sph_grid,
        rad_x,
        rad_w,
    }
}

fn tables() -> &'static EcpQuadTables {
    static TABLES: OnceLock<EcpQuadTables> = OnceLock::new();
    TABLES.get_or_init(|| build_tables(16, 36, 48))
}

/// $n$-point Gauss-Legendre nodes and weights on $[-1, 1]$.
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    let m = n.div_ceil(2);
    let nf = n as f64;
    for i in 0..m {
        let mut z = (PI * ((i as f64) + 0.75) / (nf + 0.5)).cos();
        let mut pp = 1.0;
        for _ in 0..40 {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 1..=n {
                let jf = j as f64;
                let p3 = p2;
                p2 = p1;
                p1 = ((2.0 * jf - 1.0) * z * p2 - (jf - 1.0) * p3) / jf;
            }
            pp = nf * (z * p1 - p2) / (z * z - 1.0);
            let dz = p1 / pp;
            z -= dz;
            if dz.abs() < 1.0e-15 {
                break;
            }
        }
        nodes[i] = -z;
        nodes[n - 1 - i] = z;
        let w = 2.0 / ((1.0 - z * z) * pp * pp);
        weights[i] = w;
        weights[n - 1 - i] = w;
    }
    (nodes, weights)
}

/// Scaled modified spherical Bessel function $\tilde{i}_l(x) = e^{-x} i_l(x)$ for $0 \le l \le l_{\max}$.
fn scaled_bessel_in(lmax: usize, x: f64, out: &mut [f64]) {
    if x < 1.0e-12 {
        out[0] = (-x).exp();
        for l in 1..=lmax {
            out[l] = out[l - 1] * x / ((2 * l + 1) as f64);
        }
        return;
    }
    if x < 20.0 {
        let top = lmax + 36;
        let mut f = vec![0.0; top + 2];
        f[top] = 1.0;
        for k in (1..=top).rev() {
            f[k - 1] = ((2 * k + 1) as f64) / x * f[k] + f[k + 1];
        }
        let i0 = (1.0 - (-2.0 * x).exp()) / (2.0 * x);
        let scale = i0 / f[0];
        for l in 0..=lmax {
            out[l] = f[l] * scale;
        }
        return;
    }
    let e2x = (-2.0 * x).exp();
    let i0 = (1.0 - e2x) / (2.0 * x);
    out[0] = i0;
    if lmax >= 1 {
        out[1] = ((1.0 + e2x) - (1.0 - e2x) / x) / (2.0 * x);
    }
    let up_lim = lmax.min((x * 0.8) as usize).max(1.min(lmax));
    for k in 1..up_lim {
        out[k + 1] = out[k - 1] - ((2 * k + 1) as f64) / x * out[k];
    }
    if up_lim < lmax {
        let top = lmax + 36;
        let mut f = vec![0.0; top + 2];
        f[top] = 1.0;
        for k in (up_lim + 1..=top).rev() {
            f[k - 1] = ((2 * k + 1) as f64) / x * f[k] + f[k + 1];
        }
        let scale = out[up_lim] / f[up_lim];
        for l in (up_lim + 1)..=lmax {
            out[l] = f[l] * scale;
        }
    }
}

/// Real orthonormal spherical harmonics $S_{lm}(\hat{\mathbf{u}})$ for $0 \le l \le l_{\max}$.
fn real_sph_values(lmax: usize, u: [f64; 3]) -> Vec<Vec<f64>> {
    let [x, y, z] = u;
    let mut re: Vec<Vec<f64>> = Vec::with_capacity(lmax + 1);
    let mut im: Vec<Vec<f64>> = Vec::with_capacity(lmax + 1);
    re.push(vec![1.0]);
    im.push(vec![0.0]);

    for ell in 1..=lmax {
        let mut r_row = vec![0.0; ell + 1];
        let mut i_row = vec![0.0; ell + 1];
        let sf = (((2 * ell - 1) as f64) / ((2 * ell) as f64)).sqrt();
        r_row[ell] = sf * (x * re[ell - 1][ell - 1] - y * im[ell - 1][ell - 1]);
        i_row[ell] = sf * (y * re[ell - 1][ell - 1] + x * im[ell - 1][ell - 1]);
        let sub = ((2 * ell - 1) as f64).sqrt();
        r_row[ell - 1] = sub * z * re[ell - 1][ell - 1];
        i_row[ell - 1] = sub * z * im[ell - 1][ell - 1];
        if ell >= 2 {
            for m in 0..=(ell - 2) {
                let den = (((ell + m) * (ell - m)) as f64).sqrt();
                let zf = ((2 * ell - 1) as f64) / den;
                let rf = (((ell - 1 + m) * (ell - 1 - m)) as f64).sqrt() / den;
                r_row[m] = zf * z * re[ell - 1][m] - rf * re[ell - 2][m];
                i_row[m] = zf * z * im[ell - 1][m] - rf * im[ell - 2][m];
            }
        }
        re.push(r_row);
        im.push(i_row);
    }

    let mut out = Vec::with_capacity(lmax + 1);
    for ell in 0..=lmax {
        let norm = (((2 * ell + 1) as f64) / (4.0 * PI)).sqrt();
        let mut row = vec![0.0; 2 * ell + 1];
        for m_signed in -(ell as isize)..=(ell as isize) {
            let idx = (m_signed + ell as isize) as usize;
            let m_abs = m_signed.unsigned_abs();
            row[idx] = if m_signed < 0 {
                norm * SQRT_2 * im[ell][m_abs]
            } else if m_signed == 0 {
                norm * re[ell][0]
            } else {
                norm * SQRT_2 * re[ell][m_abs]
            };
        }
        out.push(row);
    }
    out
}

#[inline]
fn poly_pow_on_grid(cnt: [u8; 3], shift: [f64; 3], max_deg: usize, pts_u: &[[f64; 3]]) -> Vec<f64> {
    let n_pts = pts_u.len();
    let mut pg = vec![0.0; (max_deg + 1) * n_pts];
    pg[..n_pts].fill(1.0);
    let mut cur_max = 0usize;
    for axis in 0..3 {
        for _ in 0..cnt[axis] {
            let sh = shift[axis];
            for d in (0..=cur_max).rev() {
                let src_off = d * n_pts;
                let dst_off = (d + 1) * n_pts;
                for g in 0..n_pts {
                    let v = pg[src_off + g];
                    pg[dst_off + g] += v * pts_u[g][axis];
                    pg[src_off + g] = v * sh;
                }
            }
            cur_max += 1;
        }
    }
    pg
}

fn eval_ecp_unnorm_cart(
    alpha_a: f64,
    ra: [f64; 3],
    tuple_a: [u8; 3],
    alpha_b: f64,
    rb: [f64; 3],
    tuple_b: [u8; 3],
    ecp: &AtomicEcp,
) -> f64 {
    eval_ecp_unnorm_cart_with_tables(alpha_a, ra, tuple_a, alpha_b, rb, tuple_b, ecp, tables())
}

#[allow(clippy::too_many_arguments)]
fn eval_ecp_unnorm_cart_with_tables(
    alpha_a: f64,
    ra: [f64; 3],
    tuple_a: [u8; 3],
    alpha_b: f64,
    rb: [f64; 3],
    tuple_b: [u8; 3],
    ecp: &AtomicEcp,
    tbl: &EcpQuadTables,
) -> f64 {
    let n_pts = tbl.pts_u.len();
    let c = ecp.center_bohr.0;
    let ca = [ra[0] - c[0], ra[1] - c[1], ra[2] - c[2]];
    let cb = [rb[0] - c[0], rb[1] - c[1], rb[2] - c[2]];
    let da2 = ca[0] * ca[0] + ca[1] * ca[1] + ca[2] * ca[2];
    let db2 = cb[0] * cb[0] + cb[1] * cb[1] + cb[2] * cb[2];
    let da = da2.sqrt();
    let db = db2.sqrt();
    let u_a = if da > 1.0e-14 {
        [ca[0] / da, ca[1] / da, ca[2] / da]
    } else {
        [0.0, 0.0, 1.0]
    };
    let u_b = if db > 1.0e-14 {
        [cb[0] / db, cb[1] / db, cb[2] / db]
    } else {
        [0.0, 0.0, 1.0]
    };

    let la = usize::from(tuple_a[0] + tuple_a[1] + tuple_a[2]);
    let lb = usize::from(tuple_b[0] + tuple_b[1] + tuple_b[2]);
    let exp_base = -alpha_a * da2 - alpha_b * db2;

    let mut total = 0.0;
    for chan in &ecp.channels {
        if chan.angular_momentum < 0 {
            // Type 1: local radial potential
            let mmax = la + lb;
            let mut pg = vec![0.0; (mmax + 1) * n_pts];
            pg[..n_pts].fill(1.0);
            let mut cur_max = 0usize;
            for (cnt, sh) in [(tuple_a, ca), (tuple_b, cb)] {
                for axis in 0..3 {
                    for _ in 0..cnt[axis] {
                        let s = -sh[axis];
                        for d in (0..=cur_max).rev() {
                            let src = d * n_pts;
                            let dst = (d + 1) * n_pts;
                            for g in 0..n_pts {
                                let v = pg[src + g];
                                pg[dst + g] += v * tbl.pts_u[g][axis];
                                pg[src + g] = v * s;
                            }
                        }
                        cur_max += 1;
                    }
                }
            }

            let k_vec = [
                2.0 * (alpha_a * ca[0] + alpha_b * cb[0]),
                2.0 * (alpha_a * ca[1] + alpha_b * cb[1]),
                2.0 * (alpha_a * ca[2] + alpha_b * cb[2]),
            ];
            let k = (k_vec[0] * k_vec[0] + k_vec[1] * k_vec[1] + k_vec[2] * k_vec[2]).sqrt();
            let u_k = if k > 1.0e-14 {
                [k_vec[0] / k, k_vec[1] / k, k_vec[2] / k]
            } else {
                [0.0, 0.0, 1.0]
            };
            let sk = real_sph_values(mmax, u_k);
            let mut deg_ang = vec![0.0; (mmax + 1) * (mmax + 1)];
            for lam in 0..=mmax {
                for d in 0..=mmax {
                    let mut sum = 0.0;
                    for g in 0..n_pts {
                        let mut s_lg = 0.0;
                        for m_idx in 0..(2 * lam + 1) {
                            s_lg += sk[lam][m_idx] * tbl.sph_grid[lam][m_idx][g];
                        }
                        sum += pg[d * n_pts + g] * tbl.pts_w[g] * s_lg;
                    }
                    deg_ang[d * (mmax + 1) + lam] = 4.0 * PI * sum;
                }
            }

            let mut bes = vec![0.0; mmax + 1];
            for term in &chan.terms {
                if term.coefficient.abs() < 1.0e-18 {
                    continue;
                }
                let p_tot = alpha_a + alpha_b + term.exponent;
                let r0 = k / (2.0 * p_tot);
                let sig = 1.0 / (2.0 * p_tot).sqrt();
                let rmin = (r0 - 12.0 * sig).max(0.0);
                let rmax = r0 + 12.0 * sig;
                if rmax <= rmin {
                    continue;
                }
                let half = 0.5 * (rmax - rmin);
                let mid = 0.5 * (rmax + rmin);
                let mut rad_sum = 0.0;
                for (&rx, &rw) in tbl.rad_x.iter().zip(tbl.rad_w.iter()) {
                    let r = half * rx + mid;
                    let wr = half * rw;
                    let exponent = exp_base - p_tot * r * r + k * r;
                    if exponent < -80.0 {
                        continue;
                    }
                    let fac = exponent.exp() * r.powi(term.r_power + 2);
                    scaled_bessel_in(mmax, k * r, &mut bes);
                    let mut inner = 0.0;
                    let mut r_pow_d = 1.0;
                    for d in 0..=mmax {
                        let row = d * (mmax + 1);
                        let mut b_acc = 0.0;
                        for lam in 0..=mmax {
                            b_acc += deg_ang[row + lam] * bes[lam];
                        }
                        inner += r_pow_d * b_acc;
                        r_pow_d *= r;
                    }
                    rad_sum += wr * fac * inner;
                }
                total += term.coefficient * rad_sum;
            }
        } else {
            // Type 2: semi-local angular projector |l_ecp, m><l_ecp, m|
            let l_ecp = chan.angular_momentum as usize;
            let n_m = 2 * l_ecp + 1;
            let la_m = la + l_ecp;
            let lb_m = lb + l_ecp;
            let pga = poly_pow_on_grid(tuple_a, [-ca[0], -ca[1], -ca[2]], la, &tbl.pts_u);
            let pgb = poly_pow_on_grid(tuple_b, [-cb[0], -cb[1], -cb[2]], lb, &tbl.pts_u);
            let ska = real_sph_values(la_m, u_a);
            let skb = real_sph_values(lb_m, u_b);

            let mut ma = vec![0.0; n_m * (la + 1) * (la_m + 1)];
            let mut mb = vec![0.0; n_m * (lb + 1) * (lb_m + 1)];
            for mi in 0..n_m {
                let se_grid = &tbl.sph_grid[l_ecp][mi];
                for lam_a in 0..=la_m {
                    for d in 0..=la {
                        let mut sum = 0.0;
                        for g in 0..n_pts {
                            let mut s_la = 0.0;
                            for mm in 0..(2 * lam_a + 1) {
                                s_la += ska[lam_a][mm] * tbl.sph_grid[lam_a][mm][g];
                            }
                            sum += pga[d * n_pts + g] * tbl.pts_w[g] * se_grid[g] * s_la;
                        }
                        ma[(mi * (la + 1) + d) * (la_m + 1) + lam_a] = 4.0 * PI * sum;
                    }
                }
                for lam_b in 0..=lb_m {
                    for d in 0..=lb {
                        let mut sum = 0.0;
                        for g in 0..n_pts {
                            let mut s_lb = 0.0;
                            for mm in 0..(2 * lam_b + 1) {
                                s_lb += skb[lam_b][mm] * tbl.sph_grid[lam_b][mm][g];
                            }
                            sum += pgb[d * n_pts + g] * tbl.pts_w[g] * se_grid[g] * s_lb;
                        }
                        mb[(mi * (lb + 1) + d) * (lb_m + 1) + lam_b] = 4.0 * PI * sum;
                    }
                }
            }

            let kas = 2.0 * alpha_a * da;
            let kbs = 2.0 * alpha_b * db;
            let mut bes_a = vec![0.0; la_m + 1];
            let mut bes_b = vec![0.0; lb_m + 1];
            let mut va = vec![0.0; n_m];
            let mut vb = vec![0.0; n_m];

            for term in &chan.terms {
                if term.coefficient.abs() < 1.0e-18 {
                    continue;
                }
                let p_tot = alpha_a + alpha_b + term.exponent;
                let r0 = (alpha_a * da + alpha_b * db) / p_tot;
                let sig = 1.0 / (2.0 * p_tot).sqrt();
                let rmin = (r0 - 12.0 * sig).max(0.0);
                let rmax = r0 + 12.0 * sig;
                if rmax <= rmin {
                    continue;
                }
                let half = 0.5 * (rmax - rmin);
                let mid = 0.5 * (rmax + rmin);
                let mut rad_sum = 0.0;
                for (&rx, &rw) in tbl.rad_x.iter().zip(tbl.rad_w.iter()) {
                    let r = half * rx + mid;
                    let wr = half * rw;
                    let exponent = exp_base - p_tot * r * r + (kas + kbs) * r;
                    if exponent < -80.0 {
                        continue;
                    }
                    let fac = exponent.exp() * r.powi(term.r_power + 2);
                    scaled_bessel_in(la_m, kas * r, &mut bes_a);
                    scaled_bessel_in(lb_m, kbs * r, &mut bes_b);
                    let mut dot = 0.0;
                    for mi in 0..n_m {
                        let mut acc_a = 0.0;
                        let mut r_pow = 1.0;
                        for d in 0..=la {
                            let row = (mi * (la + 1) + d) * (la_m + 1);
                            let mut sub = 0.0;
                            for lam_a in 0..=la_m {
                                sub += ma[row + lam_a] * bes_a[lam_a];
                            }
                            acc_a += r_pow * sub;
                            r_pow *= r;
                        }
                        va[mi] = acc_a;

                        let mut acc_b = 0.0;
                        let mut r_pow = 1.0;
                        for d in 0..=lb {
                            let row = (mi * (lb + 1) + d) * (lb_m + 1);
                            let mut sub = 0.0;
                            for lam_b in 0..=lb_m {
                                sub += mb[row + lam_b] * bes_b[lam_b];
                            }
                            acc_b += r_pow * sub;
                            r_pow *= r;
                        }
                        vb[mi] = acc_b;
                        dot += va[mi] * vb[mi];
                    }
                    rad_sum += wr * fac * dot;
                }
                total += term.coefficient * rad_sum;
            }
        }
    }
    total
}

/// Evaluate contracted ECP shell pair matrix in AO convention (Cartesian or Spherical).
fn shell_pair_ecp(
    ecps: &[AtomicEcp],
    sa: &ContractedShell,
    sb: &ContractedShell,
) -> Result<Vec<f64>> {
    let ta = cartesian_tuples(sa.angular_momentum.0);
    let tb = cartesian_tuples(sb.angular_momentum.0);
    let nca = ta.len();
    let ncb = tb.len();
    let mut v_cart = vec![0.0; nca * ncb];

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            for ecp in ecps {
                for (ia, &[ax, ay, az]) in ta.iter().enumerate() {
                    let na = cartesian_normalization(pa.exponent, ax, ay, az);
                    for (ib, &[bx, by, bz]) in tb.iter().enumerate() {
                        let nb = cartesian_normalization(pb.exponent, bx, by, bz);
                        let raw = eval_ecp_unnorm_cart(
                            pa.exponent,
                            sa.center_bohr.0,
                            [ax, ay, az],
                            pb.exponent,
                            sb.center_bohr.0,
                            [bx, by, bz],
                            ecp,
                        );
                        v_cart[ia * ncb + ib] += pa.coefficient * pb.coefficient * na * nb * raw;
                    }
                }
            }
        }
    }

    transform_shell_pair_ecp(&v_cart, sa, sb)
}

fn transform_shell_pair_ecp(
    v_cart: &[f64],
    sa: &ContractedShell,
    sb: &ContractedShell,
) -> Result<Vec<f64>> {
    let nca = sa.n_cartesian();
    let ncb = sb.n_cartesian();
    let nfa = sa.n_functions();
    let nfb = sb.n_functions();
    if nfa == nca && nfb == ncb {
        return Ok(v_cart.to_vec());
    }
    let (ra, ca, ma) = if sa.is_spherical && sa.angular_momentum.0 >= 2 {
        cartesian_to_spherical_matrix(sa.angular_momentum.0)?
    } else {
        let mut id = vec![0.0; nca * nca];
        for i in 0..nca {
            id[i * nca + i] = 1.0;
        }
        (nca, nca, id)
    };
    let (rb, cb, mb) = if sb.is_spherical && sb.angular_momentum.0 >= 2 {
        cartesian_to_spherical_matrix(sb.angular_momentum.0)?
    } else {
        let mut id = vec![0.0; ncb * ncb];
        for i in 0..ncb {
            id[i * ncb + i] = 1.0;
        }
        (ncb, ncb, id)
    };
    let mut temp = vec![0.0; ra * cb];
    for r in 0..ra {
        for j in 0..cb {
            let mut acc = 0.0;
            for k in 0..ca {
                acc += ma[r * ca + k] * v_cart[k * ncb + j];
            }
            temp[r * cb + j] = acc;
        }
    }
    let mut out = vec![0.0; ra * rb];
    for r in 0..ra {
        for s in 0..rb {
            let mut acc = 0.0;
            for j in 0..cb {
                acc += temp[r * cb + j] * mb[s * cb + j];
            }
            out[r * rb + s] = acc;
        }
    }
    Ok(out)
}

/// Compute full symmetric $N_{\text{basis}} \times N_{\text{basis}}$ ECP one-electron matrix.
pub fn compute_ecp_integrals(basis: &BasisSet) -> Result<Matrix64> {
    let n = basis.n_basis();
    let mut mat = Matrix64::zeros(n, n);
    if basis.ecps.is_empty() {
        return Ok(mat);
    }

    let n_shells = basis.shells.len();
    let mut pairs = Vec::with_capacity(n_shells * (n_shells + 1) / 2);
    for i in 0..n_shells {
        for j in 0..=i {
            pairs.push((i, j));
        }
    }

    let blocks: Vec<((usize, usize), Vec<f64>)> = pairs
        .par_iter()
        .map(|&(i, j)| {
            let blk = shell_pair_ecp(&basis.ecps, &basis.shells[i], &basis.shells[j])?;
            Ok(((i, j), blk))
        })
        .collect::<Result<Vec<_>>>()?;

    for ((i, j), blk) in blocks {
        let off_a = basis.shell_ao_offsets[i];
        let off_b = basis.shell_ao_offsets[j];
        let na = basis.shells[i].n_functions();
        let nb = basis.shells[j].n_functions();
        for a in 0..na {
            for b in 0..nb {
                let v = blk[a * nb + b];
                mat.set(off_a + a, off_b + b, v);
                if i != j {
                    mat.set(off_b + b, off_a + a, v);
                }
            }
        }
    }
    Ok(mat)
}

/// Analytical ECP nuclear gradient contribution $\sum_{\mu\nu} P_{\mu\nu} \partial V^{\text{ECP}}_{\mu\nu} / \partial \mathbf{R}_K$.
pub fn ecp_gradient_contraction(
    n_atoms: usize,
    basis: &BasisSet,
    density_p: &Matrix64,
) -> Result<Vec<[f64; 3]>> {
    if basis.ecps.is_empty() {
        return Ok(vec![[0.0; 3]; n_atoms]);
    }
    let n_shells = basis.shells.len();
    let mut pairs = Vec::with_capacity(n_shells * (n_shells + 1) / 2);
    for i in 0..n_shells {
        for j in 0..=i {
            pairs.push((i, j));
        }
    }

    let per_pair: Vec<Vec<[f64; 3]>> = pairs
        .par_iter()
        .map(|&(i, j)| {
            let sa = &basis.shells[i];
            let sb = &basis.shells[j];
            let off_a = basis.shell_ao_offsets[i];
            let off_b = basis.shell_ao_offsets[j];
            let na = sa.n_functions();
            let nb = sb.n_functions();
            let sym_mult = if i == j { 1.0 } else { 2.0 };

            // Extract AO density block and transform back to Cartesian density P_cart
            let mut p_ao = vec![0.0; na * nb];
            for a in 0..na {
                for b in 0..nb {
                    p_ao[a * nb + b] = sym_mult * density_p.get(off_a + a, off_b + b);
                }
            }
            let p_cart = back_transform_density(&p_ao, sa, sb)?;

            let ta = cartesian_tuples(sa.angular_momentum.0);
            let tb = cartesian_tuples(sb.angular_momentum.0);
            let ncb = tb.len();
            let mut g_loc = vec![[0.0; 3]; n_atoms];

            for pa in &sa.primitives {
                for pb in &sb.primitives {
                    for ecp in &basis.ecps {
                        let mut da_sum = [0.0; 3];
                        let mut db_sum = [0.0; 3];
                        for (ia, &[ax, ay, az]) in ta.iter().enumerate() {
                            let na_c = cartesian_normalization(pa.exponent, ax, ay, az);
                            for (ib, &[bx, by, bz]) in tb.iter().enumerate() {
                                let p_val = p_cart[ia * ncb + ib];
                                if p_val.abs() < 1.0e-18 {
                                    continue;
                                }
                                let nb_c = cartesian_normalization(pb.exponent, bx, by, bz);
                                let w = p_val * pa.coefficient * pb.coefficient * na_c * nb_c;
                                for axis in 0..3 {
                                    let mut a_plus = [ax, ay, az];
                                    a_plus[axis] += 1;
                                    let vp_a = eval_ecp_unnorm_cart(
                                        pa.exponent,
                                        sa.center_bohr.0,
                                        a_plus,
                                        pb.exponent,
                                        sb.center_bohr.0,
                                        [bx, by, bz],
                                        ecp,
                                    );
                                    let vm_a = if [ax, ay, az][axis] > 0 {
                                        let mut a_minus = [ax, ay, az];
                                        a_minus[axis] -= 1;
                                        f64::from([ax, ay, az][axis])
                                            * eval_ecp_unnorm_cart(
                                                pa.exponent,
                                                sa.center_bohr.0,
                                                a_minus,
                                                pb.exponent,
                                                sb.center_bohr.0,
                                                [bx, by, bz],
                                                ecp,
                                            )
                                    } else {
                                        0.0
                                    };
                                    da_sum[axis] += w * (2.0 * pa.exponent * vp_a - vm_a);

                                    let mut b_plus = [bx, by, bz];
                                    b_plus[axis] += 1;
                                    let vp_b = eval_ecp_unnorm_cart(
                                        pa.exponent,
                                        sa.center_bohr.0,
                                        [ax, ay, az],
                                        pb.exponent,
                                        sb.center_bohr.0,
                                        b_plus,
                                        ecp,
                                    );
                                    let vm_b = if [bx, by, bz][axis] > 0 {
                                        let mut b_minus = [bx, by, bz];
                                        b_minus[axis] -= 1;
                                        f64::from([bx, by, bz][axis])
                                            * eval_ecp_unnorm_cart(
                                                pa.exponent,
                                                sa.center_bohr.0,
                                                [ax, ay, az],
                                                pb.exponent,
                                                sb.center_bohr.0,
                                                b_minus,
                                                ecp,
                                            )
                                    } else {
                                        0.0
                                    };
                                    db_sum[axis] += w * (2.0 * pb.exponent * vp_b - vm_b);
                                }
                            }
                        }
                        for axis in 0..3 {
                            g_loc[sa.atom_index][axis] += da_sum[axis];
                            g_loc[sb.atom_index][axis] += db_sum[axis];
                            g_loc[ecp.atom_index][axis] -= da_sum[axis] + db_sum[axis];
                        }
                    }
                }
            }
            Ok(g_loc)
        })
        .collect::<Result<Vec<_>>>()?;

    let mut total = vec![[0.0; 3]; n_atoms];
    for g_loc in per_pair {
        for atom in 0..n_atoms {
            total[atom][0] += g_loc[atom][0];
            total[atom][1] += g_loc[atom][1];
            total[atom][2] += g_loc[atom][2];
        }
    }
    Ok(total)
}

fn back_transform_density(
    p_ao: &[f64],
    sa: &ContractedShell,
    sb: &ContractedShell,
) -> Result<Vec<f64>> {
    let nca = sa.n_cartesian();
    let ncb = sb.n_cartesian();
    let nfa = sa.n_functions();
    let nfb = sb.n_functions();
    if nfa == nca && nfb == ncb {
        return Ok(p_ao.to_vec());
    }
    let (ra, ca, ma) = if sa.is_spherical && sa.angular_momentum.0 >= 2 {
        cartesian_to_spherical_matrix(sa.angular_momentum.0)?
    } else {
        let mut id = vec![0.0; nca * nca];
        for i in 0..nca {
            id[i * nca + i] = 1.0;
        }
        (nca, nca, id)
    };
    let (rb, cb, mb) = if sb.is_spherical && sb.angular_momentum.0 >= 2 {
        cartesian_to_spherical_matrix(sb.angular_momentum.0)?
    } else {
        let mut id = vec![0.0; ncb * ncb];
        for i in 0..ncb {
            id[i * ncb + i] = 1.0;
        }
        (ncb, ncb, id)
    };
    // P_cart = M_a^T P_ao M_b
    let mut temp = vec![0.0; ca * rb];
    for k in 0..ca {
        for s in 0..rb {
            let mut acc = 0.0;
            for r in 0..ra {
                acc += ma[r * ca + k] * p_ao[r * rb + s];
            }
            temp[k * rb + s] = acc;
        }
    }
    let mut out = vec![0.0; ca * cb];
    for k in 0..ca {
        for j in 0..cb {
            let mut acc = 0.0;
            for s in 0..rb {
                acc += temp[k * rb + s] * mb[s * cb + j];
            }
            out[k * cb + j] = acc;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use basis_sets::{AngularMomentum, EcpChannel, EcpGaussianTerm, PrimitiveGaussian};
    use quantum_types::Bohr3;

    /// Closed-form radial integral:
    ///   I(k, p) = \int_0^\infty r^k exp(-p r^2) dr = \Gamma((k+1)/2) / (2 p^((k+1)/2))
    ///
    /// For non-negative integers k >= 0:
    /// - k = 0: \Gamma(1/2) / (2 p^(1/2)) = \sqrt{\pi} / (2 \sqrt{p})
    /// - k = 1: \Gamma(1)   / (2 p)       = 1 / (2 p)
    /// - k = 2: \Gamma(3/2) / (2 p^(3/2)) = \sqrt{\pi} / (4 p^(3/2))
    /// - k = 3: \Gamma(2)   / (2 p^2)     = 1 / (2 p^2)
    /// - k = 4: \Gamma(5/2) / (2 p^(5/2)) = 3 \sqrt{\pi} / (8 p^(5/2))
    fn radial_gaussian_integral(k: i32, p: f64) -> f64 {
        match k {
            0 => PI.sqrt() / (2.0 * p.sqrt()),
            1 => 1.0 / (2.0 * p),
            2 => PI.sqrt() / (4.0 * p.powf(1.5)),
            3 => 1.0 / (2.0 * p * p),
            4 => 3.0 * PI.sqrt() / (8.0 * p.powf(2.5)),
            _ => panic!("unsupported k = {k}"),
        }
    }

    fn assert_rel_close(actual: f64, expected: f64, tol: f64, label: &str) {
        let denom = expected.abs().max(1.0e-15);
        let rel = (actual - expected).abs() / denom;
        assert!(
            rel <= tol,
            "{label}: actual={actual:.16e}, expected={expected:.16e}, rel_err={rel:.3e}, ratio={:.12}",
            actual / expected
        );
    }

    /// One-center single s primitive with local term (angular_momentum = -1)
    /// for n = 0, 1, 2 (r_power = n - 2 = -2, -1, 0):
    ///   \phi_s(r) = N_s(\alpha) exp(-\alpha r^2) = R_s(r) Y_{00}(\hat r),
    ///   R_s(r) = \sqrt{4\pi} N_s(\alpha) exp(-\alpha r^2),
    ///   U_L(r) = c r^(n-2) exp(-\zeta r^2).
    ///   <\phi_s | U_L | \phi_s> = \int_0^\infty R_s(r)^2 U_L(r) r^2 dr
    ///     = 4\pi N_s(\alpha)^2 c \int_0^\infty r^n exp(-(2\alpha + \zeta) r^2) dr
    ///     = 4\pi N_s(\alpha)^2 c I(n, 2\alpha + \zeta).
    #[test]
    fn one_center_s_local_powers_n0_n1_n2() {
        let alpha = 1.35;
        let zeta = 2.7;
        let coeff = 3.25;
        let n_s = cartesian_normalization(alpha, 0, 0, 0);
        let shell_s = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            angular_momentum: AngularMomentum(0),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha,
                coefficient: 1.0,
            }],
            is_spherical: false,
        };
        for n in [0_i32, 1, 2] {
            let r_power = n - 2;
            let ecp = AtomicEcp {
                atom_index: 0,
                center_bohr: Bohr3([0.0, 0.0, 0.0]),
                n_core_electrons: 46,
                channels: vec![EcpChannel {
                    angular_momentum: -1,
                    terms: vec![EcpGaussianTerm {
                        r_power,
                        exponent: zeta,
                        coefficient: coeff,
                    }],
                }],
            };
            let mat = shell_pair_ecp(&[ecp], &shell_s, &shell_s).unwrap();
            assert_eq!(mat.len(), 1);
            let expected =
                4.0 * PI * n_s * n_s * coeff * radial_gaussian_integral(n, 2.0 * alpha + zeta);
            assert_rel_close(mat[0], expected, 1.0e-12, &format!("s local n={n}"));
        }
    }

    /// One-center single s primitive with l = 0 semilocal term:
    ///   \hat V_0 = \sum_{m=0} U_0(r) |00><00|,
    ///   <\phi_s | \hat V_0 | \phi_s> = \int_0^\infty R_s(r)^2 U_0(r) r^2 dr
    ///     = 4\pi N_s(\alpha)^2 c I(r_power + 2, 2\alpha + \zeta).
    #[test]
    fn one_center_s_semilocal_l0() {
        let alpha = 0.92;
        let zeta = 4.1;
        let coeff = 12.5;
        let n_s = cartesian_normalization(alpha, 0, 0, 0);
        let shell_s = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            angular_momentum: AngularMomentum(0),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha,
                coefficient: 1.0,
            }],
            is_spherical: false,
        };
        for n in [0_i32, 1, 2] {
            let r_power = n - 2;
            let ecp = AtomicEcp {
                atom_index: 0,
                center_bohr: Bohr3([0.0, 0.0, 0.0]),
                n_core_electrons: 46,
                channels: vec![EcpChannel {
                    angular_momentum: 0,
                    terms: vec![EcpGaussianTerm {
                        r_power,
                        exponent: zeta,
                        coefficient: coeff,
                    }],
                }],
            };
            let mat = shell_pair_ecp(&[ecp], &shell_s, &shell_s).unwrap();
            let expected =
                4.0 * PI * n_s * n_s * coeff * radial_gaussian_integral(n, 2.0 * alpha + zeta);
            assert_rel_close(mat[0], expected, 1.0e-12, &format!("s semilocal l=0 n={n}"));
        }
    }

    /// One-center single p primitive with l = 1 semilocal term:
    ///   \phi_{p_\mu}(r) = N_p(\alpha) r_\mu exp(-\alpha r^2) = R_p(r) Y_{1\mu}(\hat r),
    ///   where R_p(r) = \sqrt{4\pi / 3} N_p(\alpha) r exp(-\alpha r^2).
    ///   <\phi_{p_\mu} | \hat V_1 | \phi_{p_\nu}> = \delta_{\mu\nu} \int_0^\infty R_p(r)^2 U_1(r) r^2 dr
    ///     = \delta_{\mu\nu} (4\pi / 3) N_p(\alpha)^2 c I(r_power + 4, 2\alpha + \zeta).
    #[test]
    fn one_center_p_semilocal_l1() {
        let alpha = 1.15;
        let zeta = 3.4;
        let coeff = 7.8;
        let n_p = cartesian_normalization(alpha, 1, 0, 0);
        let shell_p = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            angular_momentum: AngularMomentum(1),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha,
                coefficient: 1.0,
            }],
            is_spherical: false,
        };
        for n in [0_i32, 1, 2] {
            let r_power = n - 2;
            let ecp = AtomicEcp {
                atom_index: 0,
                center_bohr: Bohr3([0.0, 0.0, 0.0]),
                n_core_electrons: 46,
                channels: vec![EcpChannel {
                    angular_momentum: 1,
                    terms: vec![EcpGaussianTerm {
                        r_power,
                        exponent: zeta,
                        coefficient: coeff,
                    }],
                }],
            };
            let mat = shell_pair_ecp(&[ecp], &shell_p, &shell_p).unwrap();
            assert_eq!(mat.len(), 9);
            let expected_diag = (4.0 * PI / 3.0)
                * n_p
                * n_p
                * coeff
                * radial_gaussian_integral(n + 2, 2.0 * alpha + zeta);
            for i in 0..3 {
                for j in 0..3 {
                    let v = mat[i * 3 + j];
                    if i == j {
                        assert_rel_close(
                            v,
                            expected_diag,
                            1.0e-12,
                            &format!("p semilocal l=1 n={n} diag ({i},{j})"),
                        );
                    } else {
                        assert!(
                            v.abs() < 1.0e-13 * expected_diag.abs(),
                            "p semilocal off-diag ({i},{j}) = {v:.3e}"
                        );
                    }
                }
            }
        }
    }

    /// Two-primitive contracted s shell with ContractedShell::new_normalized:
    ///   \Phi_s(r) = \sum_{i=1}^2 c_i N_s(\alpha_i) exp(-\alpha_i r^2),
    ///   <\Phi_s | U | \Phi_s> = \sum_{i,j=1}^2 c_i c_j 4\pi N_s(\alpha_i) N_s(\alpha_j)
    ///     * c_ecp I(r_power + 2, \alpha_i + \alpha_j + \zeta).
    #[test]
    fn one_center_two_primitive_contraction() {
        let exps = [3.5, 0.85];
        let raw_coeffs = [0.6, 0.5];
        let shell_s = ContractedShell::new_normalized(
            0,
            Bohr3([0.0, 0.0, 0.0]),
            AngularMomentum(0),
            &exps,
            &raw_coeffs,
            false,
            "test",
        )
        .unwrap();
        let zeta = 2.1;
        let c_ecp = -5.4;
        let r_power = -1; // n = 1
        let ecp = AtomicEcp {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            n_core_electrons: 46,
            channels: vec![EcpChannel {
                angular_momentum: -1,
                terms: vec![EcpGaussianTerm {
                    r_power,
                    exponent: zeta,
                    coefficient: c_ecp,
                }],
            }],
        };
        let mat = shell_pair_ecp(&[ecp], &shell_s, &shell_s).unwrap();
        let mut expected = 0.0;
        for pi in &shell_s.primitives {
            let ni = cartesian_normalization(pi.exponent, 0, 0, 0);
            for pj in &shell_s.primitives {
                let nj = cartesian_normalization(pj.exponent, 0, 0, 0);
                expected += pi.coefficient
                    * pj.coefficient
                    * 4.0
                    * PI
                    * ni
                    * nj
                    * c_ecp
                    * radial_gaussian_integral(1, pi.exponent + pj.exponent + zeta);
            }
        }
        assert_rel_close(mat[0], expected, 1.0e-12, "two-primitive s contraction");
    }

    /// Combination local (am = -1) + s (am = 0) + p (am = 1) on s and p shells:
    /// - <s|V|s> receives local + (l=0) semilocal (l=1 vanishes by orthogonality).
    /// - <p|V|p> receives local + (l=1) semilocal (l=0 vanishes by orthogonality).
    /// - <s|V|p> vanishes identically by parity / angular orthogonality.
    #[test]
    fn one_center_local_plus_s_plus_p() {
        let alpha_s = 1.8;
        let alpha_p = 1.1;
        let shell_s = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            angular_momentum: AngularMomentum(0),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha_s,
                coefficient: 1.0,
            }],
            is_spherical: false,
        };
        let shell_p = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            angular_momentum: AngularMomentum(1),
            primitives: vec![PrimitiveGaussian {
                exponent: alpha_p,
                coefficient: 1.0,
            }],
            is_spherical: false,
        };
        let c_loc = -10.0;
        let z_loc = 1.5;
        let c_s = 25.0;
        let z_s = 3.0;
        let c_p = 18.0;
        let z_p = 2.2;
        let ecp = AtomicEcp {
            atom_index: 0,
            center_bohr: Bohr3([0.0, 0.0, 0.0]),
            n_core_electrons: 46,
            channels: vec![
                EcpChannel {
                    angular_momentum: -1,
                    terms: vec![EcpGaussianTerm {
                        r_power: 0, // n = 2
                        exponent: z_loc,
                        coefficient: c_loc,
                    }],
                },
                EcpChannel {
                    angular_momentum: 0,
                    terms: vec![EcpGaussianTerm {
                        r_power: -2, // n = 0
                        exponent: z_s,
                        coefficient: c_s,
                    }],
                },
                EcpChannel {
                    angular_momentum: 1,
                    terms: vec![EcpGaussianTerm {
                        r_power: -1, // n = 1
                        exponent: z_p,
                        coefficient: c_p,
                    }],
                },
            ],
        };
        let n_s = cartesian_normalization(alpha_s, 0, 0, 0);
        let n_p = cartesian_normalization(alpha_p, 1, 0, 0);

        let v_ss = shell_pair_ecp(std::slice::from_ref(&ecp), &shell_s, &shell_s).unwrap();
        let exp_ss = 4.0
            * PI
            * n_s
            * n_s
            * (c_loc * radial_gaussian_integral(2, 2.0 * alpha_s + z_loc)
                + c_s * radial_gaussian_integral(0, 2.0 * alpha_s + z_s));
        assert_rel_close(v_ss[0], exp_ss, 1.0e-12, "combo <s|V|s>");

        let v_pp = shell_pair_ecp(std::slice::from_ref(&ecp), &shell_p, &shell_p).unwrap();
        let exp_pp = (4.0 * PI / 3.0)
            * n_p
            * n_p
            * (c_loc * radial_gaussian_integral(4, 2.0 * alpha_p + z_loc)
                + c_p * radial_gaussian_integral(3, 2.0 * alpha_p + z_p));
        for i in 0..3 {
            assert_rel_close(
                v_pp[i * 3 + i],
                exp_pp,
                1.0e-12,
                &format!("combo <p_{i}|V|p_{i}>"),
            );
        }

        let v_sp = shell_pair_ecp(&[ecp], &shell_s, &shell_p).unwrap();
        for (idx, &val) in v_sp.iter().enumerate() {
            assert!(val.abs() < 1.0e-13, "combo <s|V|p_{idx}> = {val:.3e}");
        }
    }

    fn build_iodine_lanl2dz_basis() -> BasisSet {
        use basis_sets::{BasisConvention, load_builtin_basis};
        use molecule_model::{Atom, Molecule};
        use quantum_types::{Charge, Element, SpinMultiplicity};
        let i_el = Element::from_symbol("I").unwrap();
        let mol = Molecule::new(
            "I",
            vec![Atom::from_bohr(i_el, Bohr3::new(0.0, 0.0, 0.0))],
            Charge(0),
            SpinMultiplicity(2),
        )
        .unwrap();
        load_builtin_basis("LANL2DZ", &mol, Some(BasisConvention::Cartesian)).unwrap()
    }

    /// Independent analytic one-center V_ecp matrix for a single-atom s/p basis:
    /// uses Gamma((k+1)/2) / (2 p^((k+1)/2)) without touching production quadrature.
    fn analytic_one_center_sp_ecp(basis: &BasisSet, allowed_channels: Option<&[i32]>) -> Matrix64 {
        let n = basis.n_basis();
        let mut mat = Matrix64::zeros(n, n);
        let ecp = &basis.ecps[0];
        for (ia, sa) in basis.shells.iter().enumerate() {
            let la = sa.angular_momentum.0;
            let off_a = basis.shell_ao_offsets[ia];
            let nfa = sa.n_functions();
            for (ib, sb) in basis.shells.iter().enumerate() {
                let lb = sb.angular_momentum.0;
                let off_b = basis.shell_ao_offsets[ib];
                if la != lb {
                    continue;
                }
                assert!(la <= 1, "analytic helper supports s and p shells only");
                let mut val = 0.0;
                for chan in &ecp.channels {
                    let am = i32::from(chan.angular_momentum);
                    if let Some(allowed) = allowed_channels
                        && !allowed.contains(&am)
                    {
                        continue;
                    }
                    // At one center, only local (am < 0) and am == la contribute.
                    if am >= 0 && am != i32::from(la) {
                        continue;
                    }
                    let ang_pref = if la == 0 { 4.0 * PI } else { 4.0 * PI / 3.0 };
                    let k_shift = if la == 0 { 2 } else { 4 };
                    for pa in &sa.primitives {
                        let na = if la == 0 {
                            cartesian_normalization(pa.exponent, 0, 0, 0)
                        } else {
                            cartesian_normalization(pa.exponent, 1, 0, 0)
                        };
                        for pb in &sb.primitives {
                            let nb = if lb == 0 {
                                cartesian_normalization(pb.exponent, 0, 0, 0)
                            } else {
                                cartesian_normalization(pb.exponent, 1, 0, 0)
                            };
                            for term in &chan.terms {
                                val += pa.coefficient
                                    * pb.coefficient
                                    * na
                                    * nb
                                    * ang_pref
                                    * term.coefficient
                                    * radial_gaussian_integral(
                                        term.r_power + k_shift,
                                        pa.exponent + pb.exponent + term.exponent,
                                    );
                            }
                        }
                    }
                }
                for m in 0..nfa {
                    mat.set(off_a + m, off_b + m, val);
                }
            }
        }
        mat
    }

    #[test]
    fn iodine_lanl2dz_analytic_vs_openqc_and_per_part() {
        let mut basis = build_iodine_lanl2dz_basis();
        let cases: &[(&str, Option<&[i32]>)] = &[
            ("all", None),
            ("local", Some(&[-1])),
            ("local+s", Some(&[-1, 0])),
            ("local+s+p", Some(&[-1, 0, 1])),
        ];
        let orig_channels = basis.ecps[0].channels.clone();
        for &(label, filter) in cases {
            basis.ecps[0].channels = match filter {
                None => orig_channels.clone(),
                Some(allowed) => orig_channels
                    .iter()
                    .filter(|c| allowed.contains(&i32::from(c.angular_momentum)))
                    .cloned()
                    .collect(),
            };
            let v_openqc = compute_ecp_integrals(&basis).unwrap();
            let v_analytic = analytic_one_center_sp_ecp(&basis, filter);
            let n = basis.n_basis();
            let mut max_abs_diff = 0.0_f64;
            let mut max_rel_diff = 0.0_f64;
            for r in 0..n {
                for c in 0..n {
                    let a = v_openqc.get(r, c);
                    let b = v_analytic.get(r, c);
                    let diff = (a - b).abs();
                    max_abs_diff = max_abs_diff.max(diff);
                    if b.abs() > 1.0e-8 {
                        max_rel_diff = max_rel_diff.max(diff / b.abs());
                    } else {
                        assert!(
                            diff <= 1.0e-12,
                            "I/LANL2DZ [{label}] zero element ({r},{c}) diff={diff:.3e}"
                        );
                    }
                }
            }
            println!(
                "I/LANL2DZ [{label}]: max_abs_diff={max_abs_diff:.3e} Eh, max_rel_diff={max_rel_diff:.3e}"
            );
            assert!(
                max_rel_diff <= 1.0e-10,
                "I/LANL2DZ [{label}] analytic vs OpenQC mismatch: max_rel_diff={max_rel_diff:.3e}"
            );
        }
    }

    #[test]
    fn iodine_lanl2dz_quadrature_convergence() {
        let basis = build_iodine_lanl2dz_basis();
        let ecp = &basis.ecps[0];
        let compute_with_tbl = |tbl: &EcpQuadTables| -> Matrix64 {
            let n = basis.n_basis();
            let mut mat = Matrix64::zeros(n, n);
            for (ia, sa) in basis.shells.iter().enumerate() {
                let ta = cartesian_tuples(sa.angular_momentum.0);
                let off_a = basis.shell_ao_offsets[ia];
                for (ib, sb) in basis.shells.iter().enumerate() {
                    let tb = cartesian_tuples(sb.angular_momentum.0);
                    let off_b = basis.shell_ao_offsets[ib];
                    for pa in &sa.primitives {
                        for pb in &sb.primitives {
                            for (a_idx, &[ax, ay, az]) in ta.iter().enumerate() {
                                let na = cartesian_normalization(pa.exponent, ax, ay, az);
                                for (b_idx, &[bx, by, bz]) in tb.iter().enumerate() {
                                    let nb = cartesian_normalization(pb.exponent, bx, by, bz);
                                    let val = pa.coefficient
                                        * pb.coefficient
                                        * na
                                        * nb
                                        * eval_ecp_unnorm_cart_with_tables(
                                            pa.exponent,
                                            sa.center_bohr.0,
                                            [ax, ay, az],
                                            pb.exponent,
                                            sb.center_bohr.0,
                                            [bx, by, bz],
                                            ecp,
                                            tbl,
                                        );
                                    mat.set(
                                        off_a + a_idx,
                                        off_b + b_idx,
                                        mat.get(off_a + a_idx, off_b + b_idx) + val,
                                    );
                                }
                            }
                        }
                    }
                }
            }
            mat
        };

        let m_base = compute_with_tbl(&build_tables(16, 36, 48));
        let grids = [
            ("2x_radial (16x36, 96r)", build_tables(16, 36, 96)),
            ("4x_radial (16x36, 192r)", build_tables(16, 36, 192)),
            ("2x_angular (32x72, 48r)", build_tables(32, 72, 48)),
        ];
        let n = basis.n_basis();
        for (label, tbl) in &grids {
            let m = compute_with_tbl(tbl);
            let mut max_diff = 0.0_f64;
            for r in 0..n {
                for c in 0..n {
                    max_diff = max_diff.max((m.get(r, c) - m_base.get(r, c)).abs());
                }
            }
            println!("I/LANL2DZ quadrature convergence [{label}]: max_change={max_diff:.3e} Eh");
            assert!(
                max_diff < 1.0e-8,
                "Quadrature under-resolved for [{label}]: max_change={max_diff:.3e}"
            );
        }
    }
}
