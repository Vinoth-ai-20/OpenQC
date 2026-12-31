//! Pure-Rust analytical two-electron repulsion integrals $(\mu\nu|\lambda\sigma)$,
//! Schwarz screening bounds, and 8-fold symmetric parallel Fock ($J/K$) contraction.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use quantum_types::Result;
use rayon::prelude::*;

use crate::boys::{boys_array, boys0};
use crate::hermite::{HermiteCoulombTable, HermiteRScratch, hermite_e_1d_into};
use crate::spherical::cartesian_to_spherical_matrix;

/// Reusable per-thread scratch buffers for zero-allocation ERI shell-quartet evaluation.
#[derive(Debug, Default, Clone)]
pub struct EriScratch {
    cart: Vec<f64>,
    cd_terms: Vec<f64>,
    ex_ab: Vec<f64>,
    ey_ab: Vec<f64>,
    ez_ab: Vec<f64>,
    ex_cd: Vec<f64>,
    ey_cd: Vec<f64>,
    ez_cd: Vec<f64>,
    r_scratch: HermiteRScratch,
    sph_out: Vec<f64>,
}

/// Shell-pair Schwarz screening matrix $Q_{IJ} = \max_{\mu \in I, \nu \in J} \sqrt{(\mu\nu|\mu\nu)}$.
#[derive(Debug, Clone)]
pub struct SchwarzMatrix {
    n_shells: usize,
    values: Vec<f64>,
    pub max_q: f64,
}

impl SchwarzMatrix {
    /// Compute exact Schwarz upper bounds for all shell pairs in parallel.
    pub fn compute(basis: &BasisSet) -> Result<Self> {
        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::SchwarzAndScreening,
        );
        let ns = basis.shells.len();
        let pairs: Vec<(usize, usize)> =
            (0..ns).flat_map(|i| (0..=i).map(move |j| (i, j))).collect();
        let hb = quantum_types::heartbeat::StageHeartbeat::start(
            "Schwarz & screening",
            Some(pairs.len() as u64),
            &format!("{} shell pairs", pairs.len()),
        );

        let pair_vals: Result<Vec<(usize, usize, f64)>> = pairs
            .into_par_iter()
            .map(|(i, j)| {
                let _busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::SchwarzAndScreening,
                );
                let sa = &basis.shells[i];
                let sb = &basis.shells[j];
                let eri = shell_quartet_eri(sa, sb, sa, sb)?;
                let na = sa.n_functions();
                let nb = sb.n_functions();
                let mut max_diag = 0.0_f64;
                for a in 0..na {
                    for b in 0..nb {
                        let idx = ((a * nb + b) * na + a) * nb + b;
                        max_diag = max_diag.max(eri[idx].abs());
                    }
                }
                hb.inc(1);
                Ok((i, j, max_diag.sqrt()))
            })
            .collect();

        let mut values = vec![0.0; ns * ns];
        let mut max_q = 0.0_f64;
        for (i, j, q) in pair_vals? {
            values[i * ns + j] = q;
            values[j * ns + i] = q;
            max_q = max_q.max(q);
        }
        hb.finish(&format!("max_Q={max_q:.3e}"));

        Ok(Self {
            n_shells: ns,
            values,
            max_q,
        })
    }

    #[inline]
    #[must_use]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.values[i * self.n_shells + j]
    }
}

/// Evaluate a shell quartet $(AB|CD)$ in chemist's notation, returning a flat buffer
/// indexed as `((a * nb + b) * nc + c) * nd + d`.
pub fn shell_quartet_eri(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
) -> Result<Vec<f64>> {
    shell_quartet_eri_omega(sa, sb, sc, sd, None)
}

/// Evaluate either standard $1/r_{12}$ (`omega == None`) or long-range $\text{erf}(\omega r_{12})/r_{12}$
/// (`omega == Some(w)`) shell quartet $(AB|CD)$ in chemist's notation.
pub fn shell_quartet_eri_omega(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    omega: Option<f64>,
) -> Result<Vec<f64>> {
    let mut scratch = EriScratch::default();
    let out = shell_quartet_eri_omega_into(sa, sb, sc, sd, omega, &mut scratch)?;
    Ok(out.to_vec())
}

const TWO_PI_25: f64 = 34.986_836_655_249_726; // 2 * pi^(5/2)

#[derive(Clone)]
pub(crate) struct PrimPairData {
    pub(crate) p: f64,
    pub(crate) inv_p: f64,
    pub(crate) px: f64,
    pub(crate) py: f64,
    pub(crate) pz: f64,
    ss_w: f64,
    bound: f64,
    pub(crate) ex: Vec<f64>,
    pub(crate) ey: Vec<f64>,
    pub(crate) ez: Vec<f64>,
    pub(crate) norms: Vec<f64>,
}

pub(crate) struct ShellPairData {
    pub(crate) la: usize,
    pub(crate) lb: usize,
    pub(crate) nca: usize,
    pub(crate) ncb: usize,
    pub(crate) j_dim: usize,
    pub(crate) t_dim: usize,
    pub(crate) tuples_a: Vec<[u8; 3]>,
    pub(crate) tuples_b: Vec<[u8; 3]>,
    pub(crate) prims: Vec<PrimPairData>,
}

pub(crate) type DfShellPair = ShellPairData;

pub(crate) fn shell_pair_data_for_df(sa: &ContractedShell, sb: &ContractedShell) -> DfShellPair {
    build_shell_pair_data(sa, sb)
}

struct ShellPairTable {
    n_shells: usize,
    pairs: Vec<ShellPairData>,
}

impl ShellPairTable {
    fn build(basis: &BasisSet) -> Self {
        let ns = basis.shells.len();
        let mut idx_pairs = Vec::with_capacity(ns * (ns + 1) / 2);
        for i in 0..ns {
            for j in 0..=i {
                idx_pairs.push((i, j));
            }
        }
        let pairs: Vec<ShellPairData> = idx_pairs
            .into_par_iter()
            .map(|(i, j)| build_shell_pair_data(&basis.shells[i], &basis.shells[j]))
            .collect();
        Self {
            n_shells: ns,
            pairs,
        }
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> &ShellPairData {
        debug_assert!(i >= j && i < self.n_shells);
        &self.pairs[i * (i + 1) / 2 + j]
    }
}

fn build_shell_pair_data(sa: &ContractedShell, sb: &ContractedShell) -> ShellPairData {
    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let nca = tuples_a.len();
    let ncb = tuples_b.len();
    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let j_dim = lb + 1;
    let t_dim = la + lb + 1;
    let mut prims = Vec::with_capacity(sa.primitives.len() * sb.primitives.len());
    let mut ex_buf = Vec::new();
    let mut ey_buf = Vec::new();
    let mut ez_buf = Vec::new();

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            let p = pa.exponent + pb.exponent;
            let inv_p = 1.0 / p;
            let px = (pa.exponent * a_pos[0] + pb.exponent * b_pos[0]) * inv_p;
            let py = (pa.exponent * a_pos[1] + pb.exponent * b_pos[1]) * inv_p;
            let pz = (pa.exponent * a_pos[2] + pb.exponent * b_pos[2]) * inv_p;
            hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[0],
                b_pos[0],
                &mut ex_buf,
            );
            hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[1],
                b_pos[1],
                &mut ey_buf,
            );
            hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[2],
                b_pos[2],
                &mut ez_buf,
            );

            let wab = pa.coefficient * pb.coefficient;
            let mut norms = Vec::with_capacity(nca * ncb);
            let mut max_w = 0.0_f64;
            for &[ax, ay, az] in &tuples_a {
                let na = cartesian_normalization(pa.exponent, ax, ay, az);
                for &[bx, by, bz] in &tuples_b {
                    let nb = cartesian_normalization(pb.exponent, bx, by, bz);
                    let w = wab * na * nb;
                    norms.push(w);
                    max_w = max_w.max(w.abs());
                }
            }
            let max_ex = ex_buf.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
            let max_ey = ey_buf.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
            let max_ez = ez_buf.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
            // Exact Cauchy-Schwarz upper bound sqrt((ab|ab)) for this primitive pair at PQ=0.
            let prim_q = {
                let two_p = 2.0 * p;
                let pre_diag = TWO_PI_25 * inv_p * inv_p / two_p.sqrt();
                let rho_diag = 0.5 * p;
                let l_ab = la + lb;
                let mut r_sc = HermiteRScratch::default();
                let r_dim = HermiteCoulombTable::compute_into(
                    2 * l_ab,
                    rho_diag,
                    [0.0, 0.0, 0.0],
                    &mut r_sc,
                );
                let r_data = &r_sc.r0;
                let mut max_diag = 0.0_f64;
                for (ia, &[ax, ay, az]) in tuples_a.iter().enumerate() {
                    let (ax, ay, az) = (ax as usize, ay as usize, az as usize);
                    for (ib, &[bx, by, bz]) in tuples_b.iter().enumerate() {
                        let (bx, by, bz) = (bx as usize, by as usize, bz as usize);
                        let w = norms[ia * ncb + ib];
                        if w.abs() < 1.0e-30 {
                            continue;
                        }
                        let mut diag = 0.0_f64;
                        let ex_off = (ax * j_dim + bx) * t_dim;
                        let ey_off = (ay * j_dim + by) * t_dim;
                        let ez_off = (az * j_dim + bz) * t_dim;
                        for t in 0..=(ax + bx) {
                            let et = ex_buf[ex_off + t];
                            if et == 0.0 {
                                continue;
                            }
                            for tau in 0..=(ax + bx) {
                                if (t + tau) & 1 != 0 {
                                    continue;
                                }
                                let st = if tau & 1 == 0 { 1.0 } else { -1.0 };
                                let et_tau = et * st * ex_buf[ex_off + tau];
                                for u in 0..=(ay + by) {
                                    let eu = ey_buf[ey_off + u];
                                    if eu == 0.0 {
                                        continue;
                                    }
                                    for nu in 0..=(ay + by) {
                                        if (u + nu) & 1 != 0 {
                                            continue;
                                        }
                                        let su = if nu & 1 == 0 { 1.0 } else { -1.0 };
                                        let etu = et_tau * eu * su * ey_buf[ey_off + nu];
                                        let r_base = ((t + tau) * r_dim + (u + nu)) * r_dim;
                                        for v in 0..=(az + bz) {
                                            let ev = ez_buf[ez_off + v];
                                            if ev == 0.0 {
                                                continue;
                                            }
                                            for phi in 0..=(az + bz) {
                                                if (v + phi) & 1 != 0 {
                                                    continue;
                                                }
                                                let sv = if phi & 1 == 0 { 1.0 } else { -1.0 };
                                                diag += etu
                                                    * ev
                                                    * sv
                                                    * ez_buf[ez_off + phi]
                                                    * r_data[r_base + v + phi];
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        max_diag = max_diag.max(w * w * diag.abs());
                    }
                }
                let _ = (max_ex, max_ey, max_ez);
                (max_diag * pre_diag).sqrt()
            };
            let bound = prim_q;
            let ss_w = if la == 0 && lb == 0 {
                norms[0] * ex_buf[0] * ey_buf[0] * ez_buf[0]
            } else {
                0.0
            };
            prims.push(PrimPairData {
                p,
                inv_p,
                px,
                py,
                pz,
                ss_w,
                bound,
                ex: ex_buf.clone(),
                ey: ey_buf.clone(),
                ez: ez_buf.clone(),
                norms,
            });
        }
    }
    prims.sort_by(|a, b| b.bound.total_cmp(&a.bound));

    ShellPairData {
        la,
        lb,
        nca,
        ncb,
        j_dim,
        t_dim,
        tuples_a,
        tuples_b,
        prims,
    }
}

/// Fast shell-quartet evaluation using precomputed [`ShellPairData`], tabulated Boys,
/// primitive-pair screening, and specialized `(ss|ss)` and `(AB|ss)` kernels.
#[cfg(target_arch = "x86_64")]
fn has_avx2_fma() -> bool {
    static HAS: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *HAS.get_or_init(|| {
        if std::env::var("OPENQC_NO_AVX2").as_deref() == Ok("1") {
            return false;
        }
        std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
    })
}

#[allow(clippy::too_many_arguments)]
fn shell_quartet_from_pairs_into<'a>(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    pair_ab: &ShellPairData,
    pair_cd: &ShellPairData,
    omega: Option<f64>,
    scratch: &'a mut EriScratch,
) -> Result<&'a [f64]> {
    #[cfg(target_arch = "x86_64")]
    if has_avx2_fma() {
        // SAFETY: `has_avx2_fma()` verified `avx2` and `fma` CPU features at startup.
        return unsafe {
            shell_quartet_from_pairs_into_avx2(sa, sb, sc, sd, pair_ab, pair_cd, omega, scratch)
        };
    }
    shell_quartet_from_pairs_into_generic(sa, sb, sc, sd, pair_ab, pair_cd, omega, scratch)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn shell_quartet_from_pairs_into_avx2<'a>(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    pair_ab: &ShellPairData,
    pair_cd: &ShellPairData,
    omega: Option<f64>,
    scratch: &'a mut EriScratch,
) -> Result<&'a [f64]> {
    shell_quartet_from_pairs_into_generic(sa, sb, sc, sd, pair_ab, pair_cd, omega, scratch)
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn shell_quartet_from_pairs_into_generic<'a>(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    pair_ab: &ShellPairData,
    pair_cd: &ShellPairData,
    omega: Option<f64>,
    scratch: &'a mut EriScratch,
) -> Result<&'a [f64]> {
    let nca = pair_ab.nca;
    let ncb = pair_ab.ncb;
    let ncc = pair_cd.nca;
    let ncd = pair_cd.ncb;
    let n_cart = nca * ncb * ncc * ncd;
    scratch.cart.clear();
    scratch.cart.resize(n_cart, 0.0);

    let la = pair_ab.la;
    let lb = pair_ab.lb;
    let lc = pair_cd.la;
    let ld = pair_cd.lb;

    if la == 0 && lb == 0 && lc == 0 && ld == 0 {
        let mut sum = 0.0_f64;
        for ab in &pair_ab.prims {
            if let Some(cd0) = pair_cd.prims.first()
                && ab.bound * cd0.bound < 1.0e-16
            {
                break;
            }
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let pre = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
                let rho = ab.p * cd.p / pq;
                let dx = ab.px - cd.px;
                let dy = ab.py - cd.py;
                let dz = ab.pz - cd.pz;
                let d2 = dx * dx + dy * dy + dz * dz;
                let f0 = match omega {
                    None => boys0(rho * d2),
                    Some(w) => {
                        let w2 = w * w;
                        let s = w2 / (w2 + rho);
                        boys0(rho * d2 * s) * s.sqrt()
                    }
                };
                sum += ab.ss_w * cd.ss_w * pre * f0;
            }
        }
        scratch.cart[0] = sum;
        return Ok(&scratch.cart);
    }

    let l_ab = la + lb;
    let l_cd = lc + ld;
    let l_tot = l_ab + l_cd;

    // Specialized fast path for (ps|ss) and (sp|ss): l_ab == 1 && l_cd == 0
    if l_ab == 1 && l_cd == 0 {
        let jab = pair_ab.j_dim;
        let tab = pair_ab.t_dim;
        let mut f_buf = [0.0_f64; 2];
        for ab in &pair_ab.prims {
            let ex0 = ab.ex[0];
            let ey0 = ab.ey[0];
            let ez0 = ab.ez[0];
            let (e1x0, e1x1, e1y0, e1y1, e1z0, e1z1) = if la == 1 {
                (
                    ab.ex[jab * tab],
                    ab.ex[jab * tab + 1],
                    ab.ey[jab * tab],
                    ab.ey[jab * tab + 1],
                    ab.ez[jab * tab],
                    ab.ez[jab * tab + 1],
                )
            } else {
                (
                    ab.ex[tab],
                    ab.ex[tab + 1],
                    ab.ey[tab],
                    ab.ey[tab + 1],
                    ab.ez[tab],
                    ab.ez[tab + 1],
                )
            };
            let w0 = ab.norms[0] * ey0 * ez0;
            let w1 = ab.norms[1] * ex0 * ez0;
            let w2 = ab.norms[2] * ex0 * ey0;
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
                let rho = ab.p * cd.p / pq;
                let dx = ab.px - cd.px;
                let dy = ab.py - cd.py;
                let dz = ab.pz - cd.pz;
                let d2 = dx * dx + dy * dy + dz * dz;
                let (r000, r100, r010, r001) = match omega {
                    None => {
                        boys_array(1, rho * d2, &mut f_buf);
                        let m2r = -2.0 * rho * f_buf[1];
                        (f_buf[0], dx * m2r, dy * m2r, dz * m2r)
                    }
                    Some(w) => {
                        let w2_om = w * w;
                        let denom = rho + w2_om;
                        let p_eff = rho * w2_om / denom;
                        let scale = (w2_om / denom).sqrt();
                        boys_array(1, p_eff * d2, &mut f_buf);
                        let m2r = -2.0 * p_eff * scale * f_buf[1];
                        (scale * f_buf[0], dx * m2r, dy * m2r, dz * m2r)
                    }
                };
                let wcd = cd.ss_w * prefactor;
                scratch.cart[0] += wcd * w0 * (e1x0 * r000 + e1x1 * r100);
                scratch.cart[1] += wcd * w1 * (e1y0 * r000 + e1y1 * r010);
                scratch.cart[2] += wcd * w2 * (e1z0 * r000 + e1z1 * r001);
            }
        }
        return Ok(&scratch.cart);
    }

    if l_cd == 0 {
        let jab = pair_ab.j_dim;
        let tab = pair_ab.t_dim;
        for ab in &pair_ab.prims {
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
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
                    None => HermiteCoulombTable::compute_into(
                        l_tot,
                        rho,
                        p_minus_q,
                        &mut scratch.r_scratch,
                    ),
                };
                let wabcd = cd.ss_w * prefactor;
                let r_data = &scratch.r_scratch.r0;
                for (ia, &[ax, ay, az]) in pair_ab.tuples_a.iter().enumerate() {
                    let ax = ax as usize;
                    let ay = ay as usize;
                    let az = az as usize;
                    for (ib, &[bx, by, bz]) in pair_ab.tuples_b.iter().enumerate() {
                        let wab_norm = ab.norms[ia * ncb + ib] * wabcd;
                        if wab_norm.abs() < 1.0e-22 {
                            continue;
                        }
                        let bx = bx as usize;
                        let by = by as usize;
                        let bz = bz as usize;
                        let mut sum = 0.0_f64;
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
                                let r_row = (t * r_dim + u) * r_dim;
                                for v in 0..=(az + bz) {
                                    sum +=
                                        etu * ab.ez[(az * jab + bz) * tab + v] * r_data[r_row + v];
                                }
                            }
                        }
                        scratch.cart[ia * ncb + ib] += sum;
                    }
                }
            }
        }
    } else if l_ab == 1 && l_cd == 1 {
        // Specialized unrolled (ps|ps) / (sp|ps) / (ps|sp) / (sp|sp) kernel (3x3 = 9 integrals).
        let tab = pair_ab.t_dim;
        let tcd = pair_cd.t_dim;
        let mut f_buf = [0.0_f64; 3];
        for ab in &pair_ab.prims {
            let ex0 = ab.ex[0];
            let ey0 = ab.ey[0];
            let ez0 = ab.ez[0];
            let a0x = ab.ex[tab];
            let a1x = ab.ex[tab + 1];
            let a0y = ab.ey[tab];
            let a1y = ab.ey[tab + 1];
            let a0z = ab.ez[tab];
            let a1z = ab.ez[tab + 1];
            let wx = ab.norms[0] * ey0 * ez0;
            let wy = ab.norms[1] * ex0 * ez0;
            let wz = ab.norms[2] * ex0 * ey0;
            let ax0 = wx * a0x;
            let ax1 = wx * a1x;
            let ay0 = wy * a0y;
            let ay1 = wy * a1y;
            let az0 = wz * a0z;
            let az1 = wz * a1z;
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
                let rho = ab.p * cd.p / pq;
                let x = ab.px - cd.px;
                let y = ab.py - cd.py;
                let z = ab.pz - cd.pz;
                let d2 = x * x + y * y + z * z;
                let (s0, s1, s2) = match omega {
                    None => {
                        boys_array(2, rho * d2, &mut f_buf);
                        let a = -2.0 * rho;
                        (f_buf[0], a * f_buf[1], a * a * f_buf[2])
                    }
                    Some(w) => {
                        let w2 = w * w;
                        let denom = rho + w2;
                        let p_eff = rho * w2 / denom;
                        let scale = (w2 / denom).sqrt();
                        boys_array(2, p_eff * d2, &mut f_buf);
                        let a = -2.0 * p_eff;
                        (
                            scale * f_buf[0],
                            scale * a * f_buf[1],
                            scale * a * a * f_buf[2],
                        )
                    }
                };
                let r000 = s0;
                let r001 = z * s1;
                let r002 = z * z * s2 + s1;
                let r010 = y * s1;
                let r011 = y * z * s2;
                let r020 = y * y * s2 + s1;
                let r100 = x * s1;
                let r101 = x * z * s2;
                let r110 = x * y * s2;
                let r200 = x * x * s2 + s1;

                let cex0 = cd.ex[0];
                let cey0 = cd.ey[0];
                let cez0 = cd.ez[0];
                let wc_x = prefactor * cd.norms[0] * cey0 * cez0;
                let wc_y = prefactor * cd.norms[1] * cex0 * cez0;
                let wc_z = prefactor * cd.norms[2] * cex0 * cey0;
                let c0_0 = wc_x * cd.ex[tcd];
                let c0_1 = -wc_x * cd.ex[tcd + 1];
                let c1_0 = wc_y * cd.ey[tcd];
                let c1_1 = -wc_y * cd.ey[tcd + 1];
                let c2_0 = wc_z * cd.ez[tcd];
                let c2_1 = -wc_z * cd.ez[tcd + 1];

                scratch.cart[0] +=
                    ax0 * (c0_0 * r000 + c0_1 * r100) + ax1 * (c0_0 * r100 + c0_1 * r200);
                scratch.cart[1] +=
                    ax0 * (c1_0 * r000 + c1_1 * r010) + ax1 * (c1_0 * r100 + c1_1 * r110);
                scratch.cart[2] +=
                    ax0 * (c2_0 * r000 + c2_1 * r001) + ax1 * (c2_0 * r100 + c2_1 * r101);
                scratch.cart[3] +=
                    ay0 * (c0_0 * r000 + c0_1 * r100) + ay1 * (c0_0 * r010 + c0_1 * r110);
                scratch.cart[4] +=
                    ay0 * (c1_0 * r000 + c1_1 * r010) + ay1 * (c1_0 * r010 + c1_1 * r020);
                scratch.cart[5] +=
                    ay0 * (c2_0 * r000 + c2_1 * r001) + ay1 * (c2_0 * r010 + c2_1 * r011);
                scratch.cart[6] +=
                    az0 * (c0_0 * r000 + c0_1 * r100) + az1 * (c0_0 * r001 + c0_1 * r101);
                scratch.cart[7] +=
                    az0 * (c1_0 * r000 + c1_1 * r010) + az1 * (c1_0 * r001 + c1_1 * r011);
                scratch.cart[8] +=
                    az0 * (c2_0 * r000 + c2_1 * r001) + az1 * (c2_0 * r001 + c2_1 * r002);
            }
        }
    } else if l_cd == 1 {
        // Specialized (AB|ps) / (AB|sp) kernel: avoids dynamic tau/nu/phi loops and cd_terms buffer.
        let jab = pair_ab.j_dim;
        let tab = pair_ab.t_dim;
        let tcd = pair_cd.t_dim;
        for ab in &pair_ab.prims {
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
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
                    None => HermiteCoulombTable::compute_into(
                        l_tot,
                        rho,
                        p_minus_q,
                        &mut scratch.r_scratch,
                    ),
                };
                let r_data = &scratch.r_scratch.r0;
                let cex0 = cd.ex[0];
                let cey0 = cd.ey[0];
                let cez0 = cd.ez[0];
                let wc_x = prefactor * cd.norms[0] * cey0 * cez0;
                let wc_y = prefactor * cd.norms[1] * cex0 * cez0;
                let wc_z = prefactor * cd.norms[2] * cex0 * cey0;
                let c0_0 = wc_x * cd.ex[tcd];
                let c0_1 = -wc_x * cd.ex[tcd + 1];
                let c1_0 = wc_y * cd.ey[tcd];
                let c1_1 = -wc_y * cd.ey[tcd + 1];
                let c2_0 = wc_z * cd.ez[tcd];
                let c2_1 = -wc_z * cd.ez[tcd + 1];

                for (ia, &[ax, ay, az]) in pair_ab.tuples_a.iter().enumerate() {
                    let ax = ax as usize;
                    let ay = ay as usize;
                    let az = az as usize;
                    for (ib, &[bx, by, bz]) in pair_ab.tuples_b.iter().enumerate() {
                        let wab_norm = ab.norms[ia * ncb + ib];
                        if wab_norm.abs() < 1.0e-22 {
                            continue;
                        }
                        let bx = bx as usize;
                        let by = by as usize;
                        let bz = bz as usize;
                        let mut s0 = 0.0_f64;
                        let mut s1 = 0.0_f64;
                        let mut s2 = 0.0_f64;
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
                                let base_r = (t * r_dim + u) * r_dim;
                                let base_rx = ((t + 1) * r_dim + u) * r_dim;
                                let base_ry = (t * r_dim + (u + 1)) * r_dim;
                                for v in 0..=(az + bz) {
                                    let etuv = etu * ab.ez[(az * jab + bz) * tab + v];
                                    let r0 = r_data[base_r + v];
                                    s0 += etuv * (c0_0 * r0 + c0_1 * r_data[base_rx + v]);
                                    s1 += etuv * (c1_0 * r0 + c1_1 * r_data[base_ry + v]);
                                    s2 += etuv * (c2_0 * r0 + c2_1 * r_data[base_r + v + 1]);
                                }
                            }
                        }
                        let out_off = (ia * ncb + ib) * 3;
                        scratch.cart[out_off] += s0;
                        scratch.cart[out_off + 1] += s1;
                        scratch.cart[out_off + 2] += s2;
                    }
                }
            }
        }
    } else {
        let jab = pair_ab.j_dim;
        let tab = pair_ab.t_dim;
        let jcd = pair_cd.j_dim;
        let tcd = pair_cd.t_dim;
        let dim_ab = l_ab + 1;
        let cd_len = ncc * ncd * dim_ab * dim_ab * dim_ab;

        for ab in &pair_ab.prims {
            for cd in &pair_cd.prims {
                if ab.bound * cd.bound < 1.0e-16 {
                    break;
                }
                let pq = ab.p + cd.p;
                let prefactor = TWO_PI_25 * ab.inv_p * cd.inv_p / pq.sqrt();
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
                    None => HermiteCoulombTable::compute_into(
                        l_tot,
                        rho,
                        p_minus_q,
                        &mut scratch.r_scratch,
                    ),
                };

                if scratch.cd_terms.len() < cd_len {
                    scratch.cd_terms.resize(cd_len, 0.0);
                }
                scratch.cd_terms[..cd_len].fill(0.0);
                let r_data = &scratch.r_scratch.r0;
                for (ic, &[cx, cy, cz]) in pair_cd.tuples_a.iter().enumerate() {
                    let cx = cx as usize;
                    let cy = cy as usize;
                    let cz = cz as usize;
                    for (id, &[dx, dy, dz]) in pair_cd.tuples_b.iter().enumerate() {
                        let wcd_norm = prefactor * cd.norms[ic * ncd + id];
                        let base_cd = (ic * ncd + id) * dim_ab * dim_ab * dim_ab;
                        let dx = dx as usize;
                        let dy = dy as usize;
                        let dz = dz as usize;
                        for tau in 0..=(cx + dx) {
                            let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                            let etau = sign_t * cd.ex[(cx * jcd + dx) * tcd + tau];
                            if etau.abs() < 1.0e-22 {
                                continue;
                            }
                            for nu in 0..=(cy + dy) {
                                let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                                let enu = sign_u * cd.ey[(cy * jcd + dy) * tcd + nu];
                                if enu.abs() < 1.0e-22 {
                                    continue;
                                }
                                for phi in 0..=(cz + dz) {
                                    let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                                    let w_herm = wcd_norm
                                        * etau
                                        * enu
                                        * sign_v
                                        * cd.ez[(cz * jcd + dz) * tcd + phi];
                                    if w_herm.abs() < 1.0e-20 {
                                        continue;
                                    }
                                    for t in 0..=l_ab {
                                        for u in 0..=(l_ab - t) {
                                            let r_off =
                                                ((t + tau) * r_dim + (u + nu)) * r_dim + phi;
                                            let c_off = base_cd + (t * dim_ab + u) * dim_ab;
                                            for v in 0..=(l_ab - t - u) {
                                                scratch.cd_terms[c_off + v] +=
                                                    w_herm * r_data[r_off + v];
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                for (ia, &[ax, ay, az]) in pair_ab.tuples_a.iter().enumerate() {
                    let ax = ax as usize;
                    let ay = ay as usize;
                    let az = az as usize;
                    for (ib, &[bx, by, bz]) in pair_ab.tuples_b.iter().enumerate() {
                        let wab_norm = ab.norms[ia * ncb + ib];
                        let ab_stride = (ia * ncb + ib) * ncc * ncd;
                        let bx = bx as usize;
                        let by = by as usize;
                        let bz = bz as usize;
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
                                    for icd in 0..(ncc * ncd) {
                                        let c_off = icd * dim_ab * dim_ab * dim_ab + tuv_off;
                                        scratch.cart[ab_stride + icd] +=
                                            etuv * scratch.cd_terms[c_off];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let needs = [
        sa.is_spherical && sa.angular_momentum.0 >= 2,
        sb.is_spherical && sb.angular_momentum.0 >= 2,
        sc.is_spherical && sc.angular_momentum.0 >= 2,
        sd.is_spherical && sd.angular_momentum.0 >= 2,
    ];
    if !needs[0] && !needs[1] && !needs[2] && !needs[3] {
        return Ok(&scratch.cart);
    }
    scratch.sph_out = transform_quartet_if_spherical(
        sa,
        sb,
        sc,
        sd,
        nca,
        ncb,
        ncc,
        ncd,
        std::mem::take(&mut scratch.cart),
    )?;
    Ok(&scratch.sph_out)
}

/// Evaluate shell quartet $(AB|CD)$ into `scratch` without per-quartet heap allocations.
pub fn shell_quartet_eri_omega_into<'a>(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    omega: Option<f64>,
    scratch: &'a mut EriScratch,
) -> Result<&'a [f64]> {
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let tuples_c = cartesian_tuples(sc.angular_momentum.0);
    let tuples_d = cartesian_tuples(sd.angular_momentum.0);

    let nca = tuples_a.len();
    let ncb = tuples_b.len();
    let ncc = tuples_c.len();
    let ncd = tuples_d.len();

    let n_cart = nca * ncb * ncc * ncd;
    scratch.cart.clear();
    scratch.cart.resize(n_cart, 0.0);

    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let c_pos = sc.center_bohr.0;
    let d_pos = sd.center_bohr.0;

    let l_ab = (sa.angular_momentum.0 + sb.angular_momentum.0) as usize;
    let l_cd = (sc.angular_momentum.0 + sd.angular_momentum.0) as usize;
    let l_tot = l_ab + l_cd;

    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let lc = sc.angular_momentum.0 as usize;
    let ld = sd.angular_momentum.0 as usize;

    let dim_ab = l_ab + 1;
    let cd_len = ncc * ncd * dim_ab * dim_ab * dim_ab;

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            let p = pa.exponent + pb.exponent;
            let px = (pa.exponent * a_pos[0] + pb.exponent * b_pos[0]) / p;
            let py = (pa.exponent * a_pos[1] + pb.exponent * b_pos[1]) / p;
            let pz = (pa.exponent * a_pos[2] + pb.exponent * b_pos[2]) / p;

            let (jab, tab) = hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[0],
                b_pos[0],
                &mut scratch.ex_ab,
            );
            hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[1],
                b_pos[1],
                &mut scratch.ey_ab,
            );
            hermite_e_1d_into(
                la,
                lb,
                pa.exponent,
                pb.exponent,
                a_pos[2],
                b_pos[2],
                &mut scratch.ez_ab,
            );
            let wab = pa.coefficient * pb.coefficient;

            for pc in &sc.primitives {
                for pd in &sd.primitives {
                    let q = pc.exponent + pd.exponent;
                    let qx = (pc.exponent * c_pos[0] + pd.exponent * d_pos[0]) / q;
                    let qy = (pc.exponent * c_pos[1] + pd.exponent * d_pos[1]) / q;
                    let qz = (pc.exponent * c_pos[2] + pd.exponent * d_pos[2]) / q;

                    let (jcd, tcd) = hermite_e_1d_into(
                        lc,
                        ld,
                        pc.exponent,
                        pd.exponent,
                        c_pos[0],
                        d_pos[0],
                        &mut scratch.ex_cd,
                    );
                    hermite_e_1d_into(
                        lc,
                        ld,
                        pc.exponent,
                        pd.exponent,
                        c_pos[1],
                        d_pos[1],
                        &mut scratch.ey_cd,
                    );
                    hermite_e_1d_into(
                        lc,
                        ld,
                        pc.exponent,
                        pd.exponent,
                        c_pos[2],
                        d_pos[2],
                        &mut scratch.ez_cd,
                    );

                    let rho = p * q / (p + q);
                    let prefactor = 2.0 * std::f64::consts::PI.powf(2.5) / (p * q * (p + q).sqrt());
                    let r_dim = match omega {
                        Some(w) => HermiteCoulombTable::compute_erf_attenuated_into(
                            l_tot,
                            rho,
                            [px - qx, py - qy, pz - qz],
                            w,
                            &mut scratch.r_scratch,
                        ),
                        None => HermiteCoulombTable::compute_into(
                            l_tot,
                            rho,
                            [px - qx, py - qy, pz - qz],
                            &mut scratch.r_scratch,
                        ),
                    };

                    let wabcd = wab * pc.coefficient * pd.coefficient * prefactor;

                    scratch.cd_terms.clear();
                    scratch.cd_terms.resize(cd_len, 0.0);
                    let r_data = &scratch.r_scratch.r0;
                    for (ic, &[cx, cy, cz]) in tuples_c.iter().enumerate() {
                        let nc_norm = cartesian_normalization(pc.exponent, cx, cy, cz);
                        let cx = cx as usize;
                        let cy = cy as usize;
                        let cz = cz as usize;
                        for (id, &[dx, dy, dz]) in tuples_d.iter().enumerate() {
                            let nd_norm = cartesian_normalization(pd.exponent, dx, dy, dz);
                            let wcd_norm = wabcd * nc_norm * nd_norm;
                            let base_cd = (ic * ncd + id) * dim_ab * dim_ab * dim_ab;

                            let dx = dx as usize;
                            let dy = dy as usize;
                            let dz = dz as usize;

                            for tau in 0..=(cx + dx) {
                                let sign_t = if tau % 2 == 0 { 1.0 } else { -1.0 };
                                let etau = sign_t * scratch.ex_cd[(cx * jcd + dx) * tcd + tau];
                                for nu in 0..=(cy + dy) {
                                    let sign_u = if nu % 2 == 0 { 1.0 } else { -1.0 };
                                    let enu = sign_u * scratch.ey_cd[(cy * jcd + dy) * tcd + nu];
                                    for phi in 0..=(cz + dz) {
                                        let sign_v = if phi % 2 == 0 { 1.0 } else { -1.0 };
                                        let w_herm = wcd_norm
                                            * etau
                                            * enu
                                            * sign_v
                                            * scratch.ez_cd[(cz * jcd + dz) * tcd + phi];
                                        if w_herm.abs() < 1.0e-20 {
                                            continue;
                                        }
                                        for t in 0..=l_ab {
                                            for u in 0..=(l_ab - t) {
                                                for v in 0..=(l_ab - t - u) {
                                                    let idx =
                                                        base_cd + (t * dim_ab + u) * dim_ab + v;
                                                    scratch.cd_terms[idx] += w_herm
                                                        * r_data[((t + tau) * r_dim + (u + nu))
                                                            * r_dim
                                                            + (v + phi)];
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }

                    for (ia, &[ax, ay, az]) in tuples_a.iter().enumerate() {
                        let na_norm = cartesian_normalization(pa.exponent, ax, ay, az);
                        let ax = ax as usize;
                        let ay = ay as usize;
                        let az = az as usize;
                        for (ib, &[bx, by, bz]) in tuples_b.iter().enumerate() {
                            let nb_norm = cartesian_normalization(pb.exponent, bx, by, bz);
                            let wab_norm = na_norm * nb_norm;
                            let ab_stride = (ia * ncb + ib) * ncc * ncd;

                            let bx = bx as usize;
                            let by = by as usize;
                            let bz = bz as usize;

                            for t in 0..=(ax + bx) {
                                let et = wab_norm * scratch.ex_ab[(ax * jab + bx) * tab + t];
                                for u in 0..=(ay + by) {
                                    let etu = et * scratch.ey_ab[(ay * jab + by) * tab + u];
                                    for v in 0..=(az + bz) {
                                        let etuv = etu * scratch.ez_ab[(az * jab + bz) * tab + v];
                                        if etuv.abs() < 1.0e-20 {
                                            continue;
                                        }
                                        let tuv_off = (t * dim_ab + u) * dim_ab + v;
                                        for icd in 0..(ncc * ncd) {
                                            let c_off = icd * dim_ab * dim_ab * dim_ab + tuv_off;
                                            scratch.cart[ab_stride + icd] +=
                                                etuv * scratch.cd_terms[c_off];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let needs = [
        sa.is_spherical && sa.angular_momentum.0 >= 2,
        sb.is_spherical && sb.angular_momentum.0 >= 2,
        sc.is_spherical && sc.angular_momentum.0 >= 2,
        sd.is_spherical && sd.angular_momentum.0 >= 2,
    ];
    if !needs[0] && !needs[1] && !needs[2] && !needs[3] {
        return Ok(&scratch.cart);
    }
    scratch.sph_out = transform_quartet_if_spherical(
        sa,
        sb,
        sc,
        sd,
        nca,
        ncb,
        ncc,
        ncd,
        std::mem::take(&mut scratch.cart),
    )?;
    Ok(&scratch.sph_out)
}

#[allow(clippy::too_many_arguments)]
fn transform_quartet_if_spherical(
    sa: &ContractedShell,
    sb: &ContractedShell,
    sc: &ContractedShell,
    sd: &ContractedShell,
    nca: usize,
    ncb: usize,
    ncc: usize,
    ncd: usize,
    cart: Vec<f64>,
) -> Result<Vec<f64>> {
    let shells = [sa, sb, sc, sd];
    let ncarts = [nca, ncb, ncc, ncd];
    let needs: Vec<bool> = shells
        .iter()
        .map(|s| s.is_spherical && s.angular_momentum.0 >= 2)
        .collect();
    if needs.iter().all(|&b| !b) {
        return Ok(cart);
    }

    let mut mats: [Option<Vec<f64>>; 4] = [None, None, None, None];
    let mut nout = ncarts;
    for k in 0..4 {
        if needs[k] {
            let (rows, cols, m) = cartesian_to_spherical_matrix(shells[k].angular_momentum.0)?;
            debug_assert_eq!(cols, ncarts[k]);
            nout[k] = rows;
            mats[k] = Some(m);
        }
    }

    // Transform one index at a time to keep complexity O(N^4) rather than O(N^8)
    let t0 = transform_axis_0(
        &cart,
        ncarts[0],
        nout[0],
        ncarts[1] * ncarts[2] * ncarts[3],
        mats[0].as_deref(),
    );
    let t1 = transform_axis_1(
        &t0,
        nout[0],
        ncarts[1],
        nout[1],
        ncarts[2] * ncarts[3],
        mats[1].as_deref(),
    );
    let t2 = transform_axis_1(
        &t1,
        nout[0] * nout[1],
        ncarts[2],
        nout[2],
        ncarts[3],
        mats[2].as_deref(),
    );
    let t3 = transform_axis_last(
        &t2,
        nout[0] * nout[1] * nout[2],
        ncarts[3],
        nout[3],
        mats[3].as_deref(),
    );
    Ok(t3)
}

fn transform_axis_0(
    src: &[f64],
    in0: usize,
    out0: usize,
    rest: usize,
    mat: Option<&[f64]>,
) -> Vec<f64> {
    let Some(m) = mat else {
        return src.to_vec();
    };
    let mut dst = vec![0.0; out0 * rest];
    for o in 0..out0 {
        for i in 0..in0 {
            let w = m[o * in0 + i];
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

fn transform_axis_1(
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
        for o in 0..out1 {
            let dst_base = (a * out1 + o) * inner;
            for i in 0..in1 {
                let w = m[o * in1 + i];
                if w == 0.0 {
                    continue;
                }
                let src_base = (a * in1 + i) * inner;
                for r in 0..inner {
                    dst[dst_base + r] += w * src[src_base + r];
                }
            }
        }
    }
    dst
}

fn transform_axis_last(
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
        for o in 0..out_last {
            let mut acc = 0.0;
            for i in 0..in_last {
                acc += m[o * in_last + i] * src[s_base + i];
            }
            dst[d_base + o] = acc;
        }
    }
    dst
}

/// Build the full 4-index ERI tensor (only for small validation systems, $N_{\text{basis}} \le 40$)
/// using 8-fold permutational symmetry.
pub fn compute_eri_tensor(basis: &BasisSet) -> Result<Vec<f64>> {
    compute_eri_tensor_omega(basis, None)
}

/// Build the full 4-index ERI tensor using $1/r_{12}$ (`None`) or $\text{erf}(\omega r_{12})/r_{12}$ (`Some(omega)`).
pub fn compute_eri_tensor_omega(basis: &BasisSet, omega: Option<f64>) -> Result<Vec<f64>> {
    let n = basis.n_basis();
    let ns = basis.shells.len();
    let mut tensor = vec![0.0; n * n * n * n];

    for i in 0..ns {
        let si = &basis.shells[i];
        let oi = basis.shell_ao_offsets[i];
        let ni = si.n_functions();
        for j in 0..=i {
            let sj = &basis.shells[j];
            let oj = basis.shell_ao_offsets[j];
            let nj = sj.n_functions();
            let ij = i * (i + 1) / 2 + j;

            for k in 0..ns {
                let sk = &basis.shells[k];
                let ok = basis.shell_ao_offsets[k];
                let nk = sk.n_functions();
                for l in 0..=k {
                    let kl = k * (k + 1) / 2 + l;
                    if kl > ij {
                        continue;
                    }
                    let sl = &basis.shells[l];
                    let ol = basis.shell_ao_offsets[l];
                    let nl = sl.n_functions();

                    let block = shell_quartet_eri_omega(si, sj, sk, sl, omega)?;
                    for a in 0..ni {
                        let p = oi + a;
                        for b in 0..nj {
                            let q = oj + b;
                            for c in 0..nk {
                                let r = ok + c;
                                for d in 0..nl {
                                    let s = ol + d;
                                    let val = block[((a * nj + b) * nk + c) * nl + d];
                                    set_8fold(&mut tensor, n, p, q, r, s, val);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(tensor)
}

#[inline]
fn set_8fold(t: &mut [f64], n: usize, p: usize, q: usize, r: usize, s: usize, val: f64) {
    let put = |t: &mut [f64], a: usize, b: usize, c: usize, d: usize| {
        t[((a * n + b) * n + c) * n + d] = val;
    };
    put(t, p, q, r, s);
    put(t, q, p, r, s);
    put(t, p, q, s, r);
    put(t, q, p, s, r);
    put(t, r, s, p, q);
    put(t, s, r, p, q);
    put(t, r, s, q, p);
    put(t, s, r, q, p);
}

/// Build integral-direct Coulomb ($J$) and Exchange ($K$) matrices in parallel using
/// density-weighted Schwarz screening (separate bounds for $J$ and $K$) and 8-fold symmetry.
pub fn build_jk_direct(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    density: &Matrix64,
    eri_threshold: f64,
) -> Result<(Matrix64, Matrix64)> {
    build_jk_direct_screened(basis, schwarz, density, eri_threshold, None, true, true)
}

/// Build long-range $\text{erf}(\omega r_{12})/r_{12}$ Exchange matrix $K^{\text{LR}}(\omega)$
/// for range-separated hybrid functionals (e.g., $\omega$B97X-D).
pub fn build_k_lr_direct(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    density: &Matrix64,
    eri_threshold: f64,
    omega: f64,
) -> Result<Matrix64> {
    let (_, k_lr) = build_jk_direct_screened(
        basis,
        schwarz,
        density,
        eri_threshold,
        Some(omega),
        false,
        true,
    )?;
    Ok(k_lr)
}

#[derive(Default)]
struct DirectJkProf {
    classes: std::collections::BTreeMap<usize, (u64, u64, u64)>, // (count, eval_ns, digest_ns)
    screened_dk: u64,
}

impl DirectJkProf {
    fn record(&mut self, key: usize, ev_ns: u64, dg_ns: u64) {
        let e = self.classes.entry(key).or_insert((0, 0, 0));
        e.0 += 1;
        e.1 += ev_ns;
        e.2 += dg_ns;
    }

    fn merge(&mut self, other: &Self) {
        self.screened_dk += other.screened_dk;
        for (&k, &(c, ev, dg)) in &other.classes {
            let e = self.classes.entry(k).or_insert((0, 0, 0));
            e.0 += c;
            e.1 += ev;
            e.2 += dg;
        }
    }

    fn print_summary(&self, total_8fold: u64, n_sig_pairs: usize, computed: u64, screened: u64) {
        const L: &[char] = &['s', 'p', 'd', 'f'];
        let mut rows: Vec<(usize, u64, u64, u64)> = self
            .classes
            .iter()
            .map(|(&k, &(c, ev, dg))| (k, c, ev, dg))
            .collect();
        rows.sort_by_key(|r| std::cmp::Reverse(r.2 + r.3));
        let tot_ev: u64 = rows.iter().map(|r| r.2).sum();
        let tot_dg: u64 = rows.iter().map(|r| r.3).sum();
        let tot = (tot_ev + tot_dg).max(1) as f64;
        eprintln!(
            "[direct-jk-prof] 8fold={total_8fold} sig_pairs={n_sig_pairs} computed={computed} screened={screened} screened_dk={} eval={:.2}s ({:.1}%) digest={:.2}s ({:.1}%)",
            self.screened_dk,
            tot_ev as f64 * 1e-9,
            100.0 * tot_ev as f64 / tot,
            tot_dg as f64 * 1e-9,
            100.0 * tot_dg as f64 / tot,
        );
        for (k, c, ev, dg) in rows.into_iter().take(10) {
            let p1 = k / 16;
            let p2 = k % 16;
            let (a, b, cc, d) = (p1 / 4, p1 % 4, p2 / 4, p2 % 4);
            let cnt = c.max(1) as f64;
            eprintln!(
                "  ({}{}|{}{}) q={:>10} eval={:>7.1} ns/q digest={:>7.1} ns/q total={:>6.2}s ({:>4.1}%)",
                L[a],
                L[b],
                L[cc],
                L[d],
                c,
                ev as f64 / cnt,
                dg as f64 / cnt,
                (ev + dg) as f64 * 1e-9,
                100.0 * (ev + dg) as f64 / tot,
            );
        }
    }
}

/// Compute symmetric shell-block density maxima `d_max[i * ns + j] = max |P_{mu,nu}|`.
fn shell_block_max_density(basis: &BasisSet, density: &Matrix64) -> (Vec<f64>, f64) {
    let ns = basis.shells.len();
    let mut d_max = vec![0.0_f64; ns * ns];
    let mut global_max = 0.0_f64;
    for i in 0..ns {
        let oi = basis.shell_ao_offsets[i];
        let ni = basis.shells[i].n_functions();
        for j in 0..=i {
            let oj = basis.shell_ao_offsets[j];
            let nj = basis.shells[j].n_functions();
            let mut m = 0.0_f64;
            for a in 0..ni {
                let p = oi + a;
                for b in 0..nj {
                    let v = density.get(p, oj + b).abs();
                    if v > m {
                        m = v;
                    }
                }
            }
            d_max[i * ns + j] = m;
            d_max[j * ns + i] = m;
            if m > global_max {
                global_max = m;
            }
        }
    }
    (d_max, global_max)
}

/// Streaming, parallel, density-weighted Schwarz-screened direct $J$/$K$ builder.
///
/// Uses separate upper bounds for Coulomb ($J$) and Exchange ($K$) from shell-block maxima of
/// `density`, avoids materializing the full quartet list in memory, and supports selective
/// `compute_j` / `compute_k` evaluation.
pub fn build_jk_direct_screened(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    density: &Matrix64,
    eri_threshold: f64,
    omega: Option<f64>,
    compute_j: bool,
    compute_k: bool,
) -> Result<(Matrix64, Matrix64)> {
    build_jk_direct_screened_filtered(
        basis,
        schwarz,
        density,
        eri_threshold,
        omega,
        compute_j,
        compute_k,
        None,
    )
}

/// Streaming, parallel, density-weighted Schwarz-screened direct $J$/$K$ builder,
/// optionally skipping shell quartets already resident in a [`SemiDirectEriCache`].
#[allow(clippy::too_many_arguments)]
pub fn build_jk_direct_screened_filtered(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    density: &Matrix64,
    eri_threshold: f64,
    omega: Option<f64>,
    compute_j: bool,
    compute_k: bool,
    skip_cached: Option<SemiDirectFilter>,
) -> Result<(Matrix64, Matrix64)> {
    let _stage =
        quantum_types::stage_timers::parallel_scope(quantum_types::stage_timers::Stage::EriJkBuild);
    let n = basis.n_basis();
    let ns = basis.shells.len();
    let n_pairs = ns * (ns + 1) / 2;
    let total_8fold = (n_pairs as u64).saturating_mul((n_pairs + 1) as u64) / 2;
    if (!compute_j && !compute_k) || n == 0 || ns == 0 {
        return Ok((Matrix64::zeros(n, n), Matrix64::zeros(n, n)));
    }

    let (d_max, global_d_max) = shell_block_max_density(basis, density);
    if global_d_max * schwarz.max_q * schwarz.max_q < eri_threshold {
        quantum_types::stage_timers::inc_eri_quartets(total_8fold, total_8fold, 0);
        return Ok((Matrix64::zeros(n, n), Matrix64::zeros(n, n)));
    }

    // Collect only significant shell pairs sorted descending by Q_ij for early-exit screening.
    let mut sig_pairs: Vec<(usize, usize, usize, f64, f64)> = Vec::with_capacity(n_pairs);
    for i in 0..ns {
        for j in 0..=i {
            let q_ij = schwarz.get(i, j);
            if q_ij * schwarz.max_q * global_d_max >= eri_threshold {
                let ij = i * (i + 1) / 2 + j;
                sig_pairs.push((i, j, ij, q_ij, d_max[i * ns + j]));
            }
        }
    }
    sig_pairs.sort_by(|a, b| b.3.total_cmp(&a.3));
    let d_vec = matrix_to_row_major(density, n);
    let d_data = d_vec.as_slice();
    let pair_table = ShellPairTable::build(basis);
    let hb = quantum_types::heartbeat::StageHeartbeat::start(
        "Direct J/K build",
        Some(sig_pairs.len() as u64),
        &format!("{} sig pairs, max|P|={global_d_max:.2e}", sig_pairs.len()),
    );
    let profile_jk = std::env::var("OPENQC_PROFILE_DIRECT_JK").ok().as_deref() == Some("1");
    let am_class_key = |a: usize, b: usize, c: usize, d: usize| -> usize {
        let (p1, p2) = if a >= b { (a, b) } else { (b, a) };
        let (q1, q2) = if c >= d { (c, d) } else { (d, c) };
        let ((x1, x2), (y1, y2)) = if (p1, p2) >= (q1, q2) {
            ((p1, p2), (q1, q2))
        } else {
            ((q1, q2), (p1, p2))
        };
        ((x1.min(3) * 4 + x2.min(3)) * 16) + (y1.min(3) * 4 + y2.min(3))
    };

    // Dynamic work queue over rows sorted descending by Q_ij: heaviest rows run first
    // across all threads (no static-split tail imbalance), and inner loop breaks early.
    let next_row = std::sync::atomic::AtomicUsize::new(0);
    let m_pairs = sig_pairs.len();
    let n_workers = rayon::current_num_threads().max(1);
    type WorkerAcc = (
        Vec<f64>,
        Vec<f64>,
        u64,
        DirectJkProf,
        EriScratch,
        BlockContractScratch,
    );
    let (j_half, k_half, computed_count, prof_stats) = (0..n_workers)
        .into_par_iter()
        .try_fold(
            || {
                (
                    vec![0.0_f64; n * n],
                    vec![0.0_f64; n * n],
                    0_u64,
                    DirectJkProf::default(),
                    EriScratch::default(),
                    BlockContractScratch::default(),
                )
            },
            |(mut j_acc, mut k_acc, mut loc_comp, mut prof, mut scratch, mut blk_sc),
             _worker_id|
             -> Result<WorkerAcc> {
                let _busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::EriJkBuild,
                );
                loop {
                    let p_idx = next_row.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if p_idx >= m_pairs {
                        break;
                    }
                    quantum_types::check_cancelled(None)?;
                    let (i0, j0, ij0, q_ij0, d_ij0) = sig_pairs[p_idx];
                    let row_d_base = if compute_j { d_ij0 } else { 0.0 };
                    let d_row_i0 = &d_max[i0 * ns..(i0 + 1) * ns];
                    let d_row_j0 = &d_max[j0 * ns..(j0 + 1) * ns];

                    for &(k0, l0, kl0, q_kl0, d_kl0) in &sig_pairs[p_idx..] {
                        let q_prod = q_ij0 * q_kl0;
                        if q_prod * global_d_max < eri_threshold {
                            break;
                        }
                        let need_j = compute_j && q_prod * row_d_base.max(d_kl0) >= eri_threshold;
                        let need_k = compute_k && {
                            let d_k = d_row_i0[k0]
                                .max(d_row_i0[l0])
                                .max(d_row_j0[k0])
                                .max(d_row_j0[l0]);
                            q_prod * d_k >= eri_threshold
                        };
                        if !need_j && !need_k {
                            if profile_jk {
                                prof.screened_dk += 1;
                            }
                            continue;
                        }
                        let (i, j, ij, k, l, kl) = if ij0 >= kl0 {
                            (i0, j0, ij0, k0, l0, kl0)
                        } else {
                            (k0, l0, kl0, i0, j0, ij0)
                        };
                        if let Some(flt) = skip_cached {
                            let score = quartet_cost_per_byte_score(basis, i, j, k, l);
                            if flt.is_cached(score, ij, kl) {
                                continue;
                            }
                        }
                        loc_comp += 1;
                        let si = &basis.shells[i];
                        let sj = &basis.shells[j];
                        let sk = &basis.shells[k];
                        let sl = &basis.shells[l];
                        let t_ev = if profile_jk {
                            Some(std::time::Instant::now())
                        } else {
                            None
                        };
                        let block = shell_quartet_from_pairs_into(
                            si,
                            sj,
                            sk,
                            sl,
                            pair_table.get(i, j),
                            pair_table.get(k, l),
                            omega,
                            &mut scratch,
                        )?;
                        let ev_ns = t_ev.map_or(0, |t| t.elapsed().as_nanos() as u64);
                        let t_dg = if profile_jk {
                            Some(std::time::Instant::now())
                        } else {
                            None
                        };
                        let oi = basis.shell_ao_offsets[i];
                        let oj = basis.shell_ao_offsets[j];
                        let ok = basis.shell_ao_offsets[k];
                        let ol = basis.shell_ao_offsets[l];
                        let ni = si.n_functions();
                        let nj = sj.n_functions();
                        let nk = sk.n_functions();
                        let nl = sl.n_functions();
                        let ij_eq = i == j;
                        let kl_eq = k == l;
                        let ij_kl_eq = (i == k) && (j == l);

                        if !ij_eq && !kl_eq && !ij_kl_eq {
                            if ni == 1 && nj == 1 && nk == 1 && nl == 1 {
                                let g = block[0];
                                if g.abs() >= 1.0e-18 {
                                    if need_j {
                                        j_acc[oi * n + oj] += 2.0 * d_data[ok * n + ol] * g;
                                        j_acc[ok * n + ol] += 2.0 * d_data[oi * n + oj] * g;
                                    }
                                    if need_k {
                                        k_acc[oi * n + ok] += d_data[oj * n + ol] * g;
                                        k_acc[oi * n + ol] += d_data[oj * n + ok] * g;
                                        k_acc[oj * n + ok] += d_data[oi * n + ol] * g;
                                        k_acc[oj * n + ol] += d_data[oi * n + ok] * g;
                                    }
                                }
                            } else if need_j && need_k {
                                contract_block_generic_jk(
                                    block,
                                    ni,
                                    nj,
                                    nk,
                                    nl,
                                    oi,
                                    oj,
                                    ok,
                                    ol,
                                    d_data,
                                    n,
                                    &mut j_acc,
                                    &mut k_acc,
                                    &mut blk_sc,
                                );
                            } else if need_j {
                                contract_block_generic_j(
                                    block,
                                    ni,
                                    nj,
                                    nk,
                                    nl,
                                    oi,
                                    oj,
                                    ok,
                                    ol,
                                    d_data,
                                    n,
                                    &mut j_acc,
                                    &mut blk_sc,
                                );
                            } else {
                                contract_block_generic_k(
                                    block,
                                    ni,
                                    nj,
                                    nk,
                                    nl,
                                    oi,
                                    oj,
                                    ok,
                                    ol,
                                    d_data,
                                    n,
                                    &mut k_acc,
                                    &mut blk_sc,
                                );
                            }
                        } else if need_j && need_k {
                            contract_block_boundary_jk(
                                block, ij_eq, kl_eq, ij_kl_eq, ni, nj, nk, nl, oi, oj, ok, ol,
                                d_data, n, &mut j_acc, &mut k_acc,
                            );
                        } else if need_j {
                            contract_block_boundary_j(
                                block, ij_eq, kl_eq, ij_kl_eq, ni, nj, nk, nl, oi, oj, ok, ol,
                                d_data, n, &mut j_acc,
                            );
                        } else {
                            contract_block_boundary_k(
                                block, ij_eq, kl_eq, ij_kl_eq, ni, nj, nk, nl, oi, oj, ok, ol,
                                d_data, n, &mut k_acc,
                            );
                        }
                        if let Some(t) = t_dg {
                            let dg_ns = t.elapsed().as_nanos() as u64;
                            let key = am_class_key(
                                si.angular_momentum.0 as usize,
                                sj.angular_momentum.0 as usize,
                                sk.angular_momentum.0 as usize,
                                sl.angular_momentum.0 as usize,
                            );
                            prof.record(key, ev_ns, dg_ns);
                        }
                    }
                    hb.inc(1);
                }
                Ok((j_acc, k_acc, loc_comp, prof, scratch, blk_sc))
            },
        )
        .map(|res| res.map(|(j, k, c, p, _, _)| (j, k, c, p)))
        .try_reduce(
            || {
                (
                    vec![0.0_f64; n * n],
                    vec![0.0_f64; n * n],
                    0_u64,
                    DirectJkProf::default(),
                )
            },
            |(mut ja, mut ka, ca, mut pa), (jb, kb, cb, pb)| {
                for idx in 0..ja.len() {
                    ja[idx] += jb[idx];
                    ka[idx] += kb[idx];
                }
                pa.merge(&pb);
                Ok((ja, ka, ca + cb, pa))
            },
        )?;

    let screened = total_8fold.saturating_sub(computed_count);
    quantum_types::stage_timers::inc_eri_quartets(total_8fold, screened, computed_count);
    if profile_jk {
        prof_stats.print_summary(total_8fold, sig_pairs.len(), computed_count, screened);
    }
    hb.finish(&format!("{computed_count} computed / {total_8fold} 8-fold"));

    let j_full = symmetrize_half(&j_half, n);
    let k_full = symmetrize_half(&k_half, n);
    Ok((
        Matrix64::from_row_major(n, n, &j_full)?,
        Matrix64::from_row_major(n, n, &k_full)?,
    ))
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn accumulate_jk_8fold_selective(
    j_mat: &mut [f64],
    k_mat: &mut [f64],
    d: &Matrix64,
    n: usize,
    p: usize,
    q: usize,
    r: usize,
    s: usize,
    eri: f64,
    need_j: bool,
    need_k: bool,
) {
    let pq_ne = p != q;
    let rs_ne = r != s;
    let same_pair = (p == r) && (q == s);

    if need_j {
        let rs_deg = if rs_ne { 2.0 } else { 1.0 };
        let j_pq = rs_deg * d.get(r, s) * eri;
        j_mat[p * n + q] += j_pq;
        if pq_ne {
            j_mat[q * n + p] += j_pq;
        }
        if !same_pair {
            let pq_deg = if pq_ne { 2.0 } else { 1.0 };
            let j_rs = pq_deg * d.get(p, q) * eri;
            j_mat[r * n + s] += j_rs;
            if rs_ne {
                j_mat[s * n + r] += j_rs;
            }
        }
    }

    if need_k {
        // Exact duplicate-free 8-fold orbit for canonical p>=q, r>=s, (pq)>=(rs)
        // Mirrors original tuples[..idx].contains(&tup) without linear scans.
        k_mat[p * n + r] += d.get(q, s) * eri;
        if pq_ne {
            k_mat[q * n + r] += d.get(p, s) * eri;
        }
        if rs_ne {
            k_mat[p * n + s] += d.get(q, r) * eri;
            if pq_ne {
                k_mat[q * n + s] += d.get(p, r) * eri;
            }
        }
        if !same_pair {
            k_mat[r * n + p] += d.get(s, q) * eri;
            if rs_ne {
                k_mat[s * n + p] += d.get(r, q) * eri;
            }
            if pq_ne {
                k_mat[r * n + q] += d.get(s, p) * eri;
                if rs_ne {
                    k_mat[s * n + q] += d.get(r, p) * eri;
                }
            }
        }
    }
}

/// Legacy wrapper retained for callers; delegates to [`accumulate_jk_8fold_selective`].
#[allow(dead_code, clippy::too_many_arguments)]
#[inline]
fn accumulate_jk_8fold(
    j_mat: &mut [f64],
    k_mat: &mut [f64],
    d: &Matrix64,
    n: usize,
    p: usize,
    q: usize,
    r: usize,
    s: usize,
    eri: f64,
) {
    accumulate_jk_8fold_selective(j_mat, k_mat, d, n, p, q, r, s, eri, true, true);
}

/// Shell-quartet block index inside [`InCoreEriCache`] (no packed 8-bit limits).
#[derive(Debug, Clone, Copy)]
pub struct CachedQuartetBlock {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub l: usize,
    pub data_offset: usize,
    pub data_len: usize,
}

/// Outcome of attempting to construct an [`InCoreEriCache`] within a byte budget.
pub enum EriCacheOutcome {
    Cached(InCoreEriCache),
    Disabled {
        needed_bytes: u64,
        budget_bytes: u64,
    },
}

/// In-core cache of Schwarz-screened unique 8-fold shell-quartet ERI blocks.
#[derive(Debug, Clone)]
pub struct InCoreEriCache {
    pub blocks: Vec<CachedQuartetBlock>,
    pub data: Vec<f64>,
    pub total_8fold: u64,
    pub screened: u64,
    pub computed: u64,
    pub bytes_used: u64,
    pub build_secs: f64,
}

impl InCoreEriCache {
    /// Estimate the exact byte footprint and build the cache if it fits `budget_bytes`.
    pub fn try_build(
        basis: &BasisSet,
        schwarz: &SchwarzMatrix,
        eri_threshold: f64,
        omega: Option<f64>,
        budget_bytes: u64,
    ) -> Result<EriCacheOutcome> {
        let ns = basis.shells.len();
        let n_pairs = ns * (ns + 1) / 2;
        let total_8fold = (n_pairs * (n_pairs + 1) / 2) as u64;

        let env_disabled = std::env::var("OPENQC_ERI_CACHE").ok().as_deref() == Some("0");
        if env_disabled || budget_bytes == 0 {
            quantum_types::stage_timers::record_eri_cache_decision(0, budget_bytes);
            return Ok(EriCacheOutcome::Disabled {
                needed_bytes: 0,
                budget_bytes,
            });
        }

        let block_meta_bytes = std::mem::size_of::<CachedQuartetBlock>() as u64;
        let mut sig_pairs: Vec<(usize, usize, usize, f64, u64)> = Vec::new();
        for i in 0..ns {
            let ni = basis.shells[i].n_functions() as u64;
            for (j, sj) in basis.shells.iter().enumerate().take(i + 1) {
                let q_ij = schwarz.get(i, j);
                if q_ij * schwarz.max_q >= eri_threshold {
                    let nj = sj.n_functions() as u64;
                    let ij = i * (i + 1) / 2 + j;
                    sig_pairs.push((i, j, ij, q_ij, ni * nj));
                }
            }
        }
        sig_pairs.sort_by(|a, b| b.3.total_cmp(&a.3));

        // Zero-allocation parallel size estimate with early exit when q_ij * q_kl < eri_threshold.
        let (computed, total_f64): (u64, u64) = (0..sig_pairs.len())
            .into_par_iter()
            .map(|a| {
                let (_, _, _, q_ij, nf_ij) = sig_pairs[a];
                let mut loc_q = 0_u64;
                let mut loc_f = 0_u64;
                for &(_, _, _, q_kl, nf_kl) in &sig_pairs[a..] {
                    if q_ij * q_kl < eri_threshold {
                        break;
                    }
                    loc_q += 1;
                    loc_f = loc_f.saturating_add(nf_ij.saturating_mul(nf_kl));
                }
                (loc_q, loc_f)
            })
            .reduce(|| (0, 0), |(qa, fa), (qb, fb)| (qa + qb, fa + fb));

        let screened = total_8fold.saturating_sub(computed);
        let needed_bytes = computed
            .saturating_mul(block_meta_bytes)
            .saturating_add(total_f64.saturating_mul(8));

        quantum_types::stage_timers::record_eri_cache_decision(needed_bytes, budget_bytes);
        if needed_bytes > budget_bytes {
            return Ok(EriCacheOutcome::Disabled {
                needed_bytes,
                budget_bytes,
            });
        }

        // Only materialize the quartet list once we know it fits inside budget_bytes.
        let mut quartets = Vec::with_capacity(computed as usize);
        for a in 0..sig_pairs.len() {
            let (i, j, ij, q_ij, _) = sig_pairs[a];
            for &(k, l, kl, q_kl, _) in &sig_pairs[a..] {
                if q_ij * q_kl < eri_threshold {
                    break;
                }
                if ij >= kl {
                    quartets.push((i, j, k, l));
                } else {
                    quartets.push((k, l, i, j));
                }
            }
        }

        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::EriCacheBuild,
        );
        let t0 = std::time::Instant::now();

        let quartet_cost = |&(i, j, k, l): &(usize, usize, usize, usize)| -> u64 {
            let sa = &basis.shells[i];
            let sb = &basis.shells[j];
            let sc = &basis.shells[k];
            let sd = &basis.shells[l];
            let prims = (sa.primitives.len()
                * sb.primitives.len()
                * sc.primitives.len()
                * sd.primitives.len()) as u64;
            let funcs =
                (sa.n_cartesian() * sb.n_cartesian() * sc.n_cartesian() * sd.n_cartesian()) as u64;
            prims.saturating_mul(funcs).max(1)
        };
        let total_cost: u64 = quartets.iter().map(quartet_cost).sum();
        let n_chunks_target = (rayon::current_num_threads() * 16).max(1) as u64;
        let target_cost = (total_cost / n_chunks_target).max(1);
        let mut chunks: Vec<&[(usize, usize, usize, usize)]> = Vec::new();
        let mut start = 0usize;
        let mut acc_cost = 0u64;
        for (idx, q) in quartets.iter().enumerate() {
            acc_cost = acc_cost.saturating_add(quartet_cost(q));
            if acc_cost >= target_cost || idx - start + 1 >= 512 {
                chunks.push(&quartets[start..=idx]);
                start = idx + 1;
                acc_cost = 0;
            }
        }
        if start < quartets.len() {
            chunks.push(&quartets[start..]);
        }

        let pair_table = ShellPairTable::build(basis);
        let chunk_outputs: Vec<(Vec<CachedQuartetBlock>, Vec<f64>)> = chunks
            .into_par_iter()
            .map(|chunk| -> Result<(Vec<CachedQuartetBlock>, Vec<f64>)> {
                let _busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::EriCacheBuild,
                );
                let mut scratch = EriScratch::default();
                let mut local_blocks = Vec::with_capacity(chunk.len());
                let mut local_data = Vec::new();
                for &(i, j, k, l) in chunk {
                    quantum_types::check_cancelled(None)?;
                    let si = &basis.shells[i];
                    let sj = &basis.shells[j];
                    let sk = &basis.shells[k];
                    let sl = &basis.shells[l];
                    let block = shell_quartet_from_pairs_into(
                        si,
                        sj,
                        sk,
                        sl,
                        pair_table.get(i, j),
                        pair_table.get(k, l),
                        omega,
                        &mut scratch,
                    )?;
                    let offset = local_data.len();
                    local_data.extend_from_slice(block);
                    local_blocks.push(CachedQuartetBlock {
                        i,
                        j,
                        k,
                        l,
                        data_offset: offset,
                        data_len: block.len(),
                    });
                }
                Ok((local_blocks, local_data))
            })
            .collect::<Result<Vec<_>>>()?;

        let mut blocks = Vec::with_capacity(quartets.len());
        let mut data = Vec::with_capacity(total_f64 as usize);
        for (mut c_blocks, c_data) in chunk_outputs {
            let base_off = data.len();
            data.extend_from_slice(&c_data);
            for b in &mut c_blocks {
                b.data_offset += base_off;
            }
            blocks.extend(c_blocks);
        }

        let build_ns = t0.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64;
        let build_secs = build_ns as f64 / 1.0e9;
        let bytes_used = (blocks.len() * std::mem::size_of::<CachedQuartetBlock>()
            + data.len() * std::mem::size_of::<f64>()) as u64;
        quantum_types::stage_timers::record_eri_cache(bytes_used, build_ns);
        quantum_types::stage_timers::record_eri_cache_integrals(data.len() as u64);

        Ok(EriCacheOutcome::Cached(Self {
            blocks,
            data,
            total_8fold,
            screened,
            computed,
            bytes_used,
            build_secs,
        }))
    }

    /// Reference (original unoptimized) cached J/K contraction kept under `cfg(test)` for parity.
    #[cfg(test)]
    pub fn contract_jk_reference(
        &self,
        basis: &BasisSet,
        density: &Matrix64,
    ) -> Result<(Matrix64, Matrix64)> {
        let n = basis.n_basis();
        let (j_flat, k_flat) = self
            .blocks
            .par_chunks(256)
            .try_fold(
                || (vec![0.0; n * n], vec![0.0; n * n]),
                |(mut j_acc, mut k_acc), chunk| -> Result<(Vec<f64>, Vec<f64>)> {
                    for blk in chunk {
                        let si = &basis.shells[blk.i];
                        let sj = &basis.shells[blk.j];
                        let sk = &basis.shells[blk.k];
                        let sl = &basis.shells[blk.l];
                        let oi = basis.shell_ao_offsets[blk.i];
                        let oj = basis.shell_ao_offsets[blk.j];
                        let ok = basis.shell_ao_offsets[blk.k];
                        let ol = basis.shell_ao_offsets[blk.l];
                        let ni = si.n_functions();
                        let nj = sj.n_functions();
                        let nk = sk.n_functions();
                        let nl = sl.n_functions();
                        let block = &self.data[blk.data_offset..blk.data_offset + blk.data_len];
                        let ij_eq = blk.i == blk.j;
                        let kl_eq = blk.k == blk.l;
                        let ij_kl_eq = (blk.i == blk.k) && (blk.j == blk.l);
                        for a in 0..ni {
                            let p = oi + a;
                            for b in 0..nj {
                                let q = oj + b;
                                if ij_eq && q > p {
                                    continue;
                                }
                                let pq = p * (p + 1) / 2 + q;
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
                                        let eri = block[((a * nj + b) * nk + c) * nl + d];
                                        if eri.abs() < 1.0e-18 {
                                            continue;
                                        }
                                        accumulate_jk_8fold(
                                            &mut j_acc, &mut k_acc, density, n, p, q, r, s, eri,
                                        );
                                    }
                                }
                            }
                        }
                    }
                    Ok((j_acc, k_acc))
                },
            )
            .try_reduce(
                || (vec![0.0; n * n], vec![0.0; n * n]),
                |(mut ja, mut ka), (jb, kb)| {
                    for idx in 0..ja.len() {
                        ja[idx] += jb[idx];
                        ka[idx] += kb[idx];
                    }
                    Ok((ja, ka))
                },
            )?;
        Ok((
            Matrix64::from_row_major(n, n, &j_flat)?,
            Matrix64::from_row_major(n, n, &k_flat)?,
        ))
    }

    fn balance_chunks(&self) -> Vec<&[CachedQuartetBlock]> {
        let total_ints: u64 = self.blocks.iter().map(|b| b.data_len as u64).sum();
        let n_chunks_target = (rayon::current_num_threads() * 8).max(1) as u64;
        let target_ints = (total_ints / n_chunks_target).max(1);
        let mut chunks = Vec::new();
        let mut start = 0usize;
        let mut acc = 0u64;
        for (idx, b) in self.blocks.iter().enumerate() {
            acc = acc.saturating_add(b.data_len as u64);
            if acc >= target_ints || idx - start + 1 >= 512 {
                chunks.push(&self.blocks[start..=idx]);
                start = idx + 1;
                acc = 0;
            }
        }
        if start < self.blocks.len() {
            chunks.push(&self.blocks[start..]);
        }
        chunks
    }

    /// Contract Coulomb ($J$) matrix only from cached shell-quartet blocks (for pure functionals).
    pub fn contract_j(&self, basis: &BasisSet, density: &Matrix64) -> Result<Matrix64> {
        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::EriCachedContraction,
        );
        quantum_types::stage_timers::inc_eri_quartets(
            self.total_8fold,
            self.screened,
            self.computed,
        );
        let n = basis.n_basis();
        let d_vec = matrix_to_row_major(density, n);
        let d_data = d_vec.as_slice();
        let chunks = self.balance_chunks();
        let use_avx2 = {
            #[cfg(target_arch = "x86_64")]
            {
                has_avx2_fma()
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                false
            }
        };

        let j_half = chunks
            .into_par_iter()
            .try_fold(
                || (vec![0.0; n * n], BlockContractScratch::default()),
                |(mut j_acc, mut sc), chunk| -> Result<(Vec<f64>, BlockContractScratch)> {
                    let _busy = quantum_types::stage_timers::thread_busy_scope(
                        quantum_types::stage_timers::Stage::EriCachedContraction,
                    );
                    for blk in chunk {
                        quantum_types::check_cancelled(None)?;
                        let oi = basis.shell_ao_offsets[blk.i];
                        let oj = basis.shell_ao_offsets[blk.j];
                        let ok = basis.shell_ao_offsets[blk.k];
                        let ol = basis.shell_ao_offsets[blk.l];
                        let ni = basis.shells[blk.i].n_functions();
                        let nj = basis.shells[blk.j].n_functions();
                        let nk = basis.shells[blk.k].n_functions();
                        let nl = basis.shells[blk.l].n_functions();
                        let block = &self.data[blk.data_offset..blk.data_offset + blk.data_len];
                        if blk.i != blk.j && blk.k != blk.l && !(blk.i == blk.k && blk.j == blk.l) {
                            #[cfg(target_arch = "x86_64")]
                            if use_avx2 {
                                // SAFETY: `has_avx2_fma()` verified `avx2` and `fma` support.
                                unsafe {
                                    contract_block_generic_j_avx2(
                                        block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n,
                                        &mut j_acc, &mut sc,
                                    );
                                }
                                continue;
                            }
                            let _ = use_avx2;
                            contract_block_generic_j(
                                block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n, &mut j_acc,
                                &mut sc,
                            );
                        } else {
                            contract_block_boundary_j(
                                block,
                                blk.i == blk.j,
                                blk.k == blk.l,
                                blk.i == blk.k && blk.j == blk.l,
                                ni,
                                nj,
                                nk,
                                nl,
                                oi,
                                oj,
                                ok,
                                ol,
                                d_data,
                                n,
                                &mut j_acc,
                            );
                        }
                    }
                    Ok((j_acc, sc))
                },
            )
            .map(|res| res.map(|(j, _)| j))
            .try_reduce(
                || vec![0.0; n * n],
                |mut ja, jb| {
                    for (a, b) in ja.iter_mut().zip(jb.iter()) {
                        *a += *b;
                    }
                    Ok(ja)
                },
            )?;

        let j_full = symmetrize_half(&j_half, n);
        Matrix64::from_row_major(n, n, &j_full)
    }

    /// Contract Coulomb ($J$) and Exchange ($K$) matrices from cached shell-quartet blocks.
    #[allow(clippy::too_many_arguments)]
    pub fn contract_jk(
        &self,
        basis: &BasisSet,
        density: &Matrix64,
    ) -> Result<(Matrix64, Matrix64)> {
        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::EriCachedContraction,
        );
        quantum_types::stage_timers::inc_eri_quartets(
            self.total_8fold,
            self.screened,
            self.computed,
        );
        let n = basis.n_basis();
        let d_vec = matrix_to_row_major(density, n);
        let d_data = d_vec.as_slice();
        let chunks = self.balance_chunks();
        let use_avx2 = {
            #[cfg(target_arch = "x86_64")]
            {
                has_avx2_fma()
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                false
            }
        };

        let (j_half, k_half) = chunks
            .into_par_iter()
            .try_fold(
                || {
                    (
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        BlockContractScratch::default(),
                    )
                },
                |(mut j_acc, mut k_acc, mut sc),
                 chunk|
                 -> Result<(Vec<f64>, Vec<f64>, BlockContractScratch)> {
                    let _busy = quantum_types::stage_timers::thread_busy_scope(
                        quantum_types::stage_timers::Stage::EriCachedContraction,
                    );
                    for blk in chunk {
                        let oi = basis.shell_ao_offsets[blk.i];
                        let oj = basis.shell_ao_offsets[blk.j];
                        let ok = basis.shell_ao_offsets[blk.k];
                        let ol = basis.shell_ao_offsets[blk.l];
                        let ni = basis.shells[blk.i].n_functions();
                        let nj = basis.shells[blk.j].n_functions();
                        let nk = basis.shells[blk.k].n_functions();
                        let nl = basis.shells[blk.l].n_functions();
                        let block = &self.data[blk.data_offset..blk.data_offset + blk.data_len];
                        if blk.i != blk.j && blk.k != blk.l && !(blk.i == blk.k && blk.j == blk.l) {
                            if ni == 1 && nj == 1 && nk == 1 && nl == 1 {
                                let g = block[0];
                                let d_ij = d_data[oi * n + oj];
                                let d_kl = d_data[ok * n + ol];
                                j_acc[oi * n + oj] += 2.0 * d_kl * g;
                                j_acc[ok * n + ol] += 2.0 * d_ij * g;
                                k_acc[oi * n + ok] += d_data[oj * n + ol] * g;
                                k_acc[oi * n + ol] += d_data[oj * n + ok] * g;
                                k_acc[oj * n + ok] += d_data[oi * n + ol] * g;
                                k_acc[oj * n + ol] += d_data[oi * n + ok] * g;
                                continue;
                            }
                            #[cfg(target_arch = "x86_64")]
                            if use_avx2 {
                                // SAFETY: `has_avx2_fma()` verified `avx2` and `fma` support.
                                unsafe {
                                    contract_block_generic_jk_avx2(
                                        block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n,
                                        &mut j_acc, &mut k_acc, &mut sc,
                                    );
                                }
                                continue;
                            }
                            let _ = use_avx2;
                            contract_block_generic_jk(
                                block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n, &mut j_acc,
                                &mut k_acc, &mut sc,
                            );
                        } else {
                            contract_block_boundary_jk(
                                block,
                                blk.i == blk.j,
                                blk.k == blk.l,
                                blk.i == blk.k && blk.j == blk.l,
                                ni,
                                nj,
                                nk,
                                nl,
                                oi,
                                oj,
                                ok,
                                ol,
                                d_data,
                                n,
                                &mut j_acc,
                                &mut k_acc,
                            );
                        }
                    }
                    quantum_types::check_cancelled(None)?;
                    Ok((j_acc, k_acc, sc))
                },
            )
            .map(|res| res.map(|(j, k, _)| (j, k)))
            .try_reduce(
                || (vec![0.0; n * n], vec![0.0; n * n]),
                |(mut ja, mut ka), (jb, kb)| {
                    for (a, b) in ja.iter_mut().zip(jb.iter()) {
                        *a += *b;
                    }
                    for (a, b) in ka.iter_mut().zip(kb.iter()) {
                        *a += *b;
                    }
                    Ok((ja, ka))
                },
            )?;

        let j_full = symmetrize_half(&j_half, n);
        let k_full = symmetrize_half(&k_half, n);
        Ok((
            Matrix64::from_row_major(n, n, &j_full)?,
            Matrix64::from_row_major(n, n, &k_full)?,
        ))
    }

    /// Contract alpha and beta Coulomb/Exchange matrices in a single pass over the cached blocks.
    pub fn contract_jk_spin_pair(
        &self,
        basis: &BasisSet,
        p_alpha: &Matrix64,
        p_beta: &Matrix64,
    ) -> Result<(Matrix64, Matrix64, Matrix64, Matrix64)> {
        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::EriCachedContraction,
        );
        quantum_types::stage_timers::inc_eri_quartets(
            self.total_8fold,
            self.screened,
            self.computed,
        );
        let n = basis.n_basis();
        let da_vec = matrix_to_row_major(p_alpha, n);
        let db_vec = matrix_to_row_major(p_beta, n);
        let da = da_vec.as_slice();
        let db = db_vec.as_slice();
        let chunks = self.balance_chunks();
        let use_avx2 = {
            #[cfg(target_arch = "x86_64")]
            {
                has_avx2_fma()
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                false
            }
        };

        type SpinPairFold = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, BlockContractScratch);
        let (ja_h, ka_h, jb_h, kb_h) = chunks
            .into_par_iter()
            .try_fold(
                || {
                    (
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        BlockContractScratch::default(),
                    )
                },
                |(mut ja, mut ka, mut jb, mut kb, mut sc), chunk| -> Result<SpinPairFold> {
                    let _busy = quantum_types::stage_timers::thread_busy_scope(
                        quantum_types::stage_timers::Stage::EriCachedContraction,
                    );
                    for blk in chunk {
                        quantum_types::check_cancelled(None)?;
                        let oi = basis.shell_ao_offsets[blk.i];
                        let oj = basis.shell_ao_offsets[blk.j];
                        let ok = basis.shell_ao_offsets[blk.k];
                        let ol = basis.shell_ao_offsets[blk.l];
                        let ni = basis.shells[blk.i].n_functions();
                        let nj = basis.shells[blk.j].n_functions();
                        let nk = basis.shells[blk.k].n_functions();
                        let nl = basis.shells[blk.l].n_functions();
                        let block = &self.data[blk.data_offset..blk.data_offset + blk.data_len];
                        if blk.i != blk.j && blk.k != blk.l && !(blk.i == blk.k && blk.j == blk.l) {
                            #[cfg(target_arch = "x86_64")]
                            if use_avx2 {
                                // SAFETY: `has_avx2_fma()` verified `avx2` and `fma` support.
                                unsafe {
                                    contract_block_generic_jk_spin_pair_avx2(
                                        block, ni, nj, nk, nl, oi, oj, ok, ol, da, db, n, &mut ja,
                                        &mut ka, &mut jb, &mut kb, &mut sc,
                                    );
                                }
                                continue;
                            }
                            let _ = use_avx2;
                            contract_block_generic_jk_spin_pair(
                                block, ni, nj, nk, nl, oi, oj, ok, ol, da, db, n, &mut ja, &mut ka,
                                &mut jb, &mut kb, &mut sc,
                            );
                        } else {
                            let ij_eq = blk.i == blk.j;
                            let kl_eq = blk.k == blk.l;
                            let ij_kl_eq = blk.i == blk.k && blk.j == blk.l;
                            contract_block_boundary_jk(
                                block, ij_eq, kl_eq, ij_kl_eq, ni, nj, nk, nl, oi, oj, ok, ol, da,
                                n, &mut ja, &mut ka,
                            );
                            contract_block_boundary_jk(
                                block, ij_eq, kl_eq, ij_kl_eq, ni, nj, nk, nl, oi, oj, ok, ol, db,
                                n, &mut jb, &mut kb,
                            );
                        }
                    }
                    Ok((ja, ka, jb, kb, sc))
                },
            )
            .map(|res| res.map(|(ja, ka, jb, kb, _)| (ja, ka, jb, kb)))
            .try_reduce(
                || {
                    (
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                        vec![0.0; n * n],
                    )
                },
                |(mut ja1, mut ka1, mut jb1, mut kb1), (ja2, ka2, jb2, kb2)| {
                    for (a, b) in ja1.iter_mut().zip(ja2.iter()) {
                        *a += *b;
                    }
                    for (a, b) in ka1.iter_mut().zip(ka2.iter()) {
                        *a += *b;
                    }
                    for (a, b) in jb1.iter_mut().zip(jb2.iter()) {
                        *a += *b;
                    }
                    for (a, b) in kb1.iter_mut().zip(kb2.iter()) {
                        *a += *b;
                    }
                    Ok((ja1, ka1, jb1, kb1))
                },
            )?;

        Ok((
            Matrix64::from_row_major(n, n, &symmetrize_half(&ja_h, n))?,
            Matrix64::from_row_major(n, n, &symmetrize_half(&ka_h, n))?,
            Matrix64::from_row_major(n, n, &symmetrize_half(&jb_h, n))?,
            Matrix64::from_row_major(n, n, &symmetrize_half(&kb_h, n))?,
        ))
    }

    /// Contract exchange-like matrices $K_{\mu\nu}[D] = -\frac{c_x}{2} \sum_{\lambda\sigma} (\mu\lambda|\nu\sigma) D_{\lambda\sigma}$
    /// for one or more real **antisymmetric** density matrices $D^T = -D$ (used by magnetic GIAO CPHF)
    /// in a single parallel pass over cached 8-fold unique shell-quartet blocks.
    pub fn contract_k_antisym_batch(
        &self,
        basis: &BasisSet,
        d_aos: &[&[f64]],
        exchange_scale: f64,
    ) -> Result<Vec<Matrix64>> {
        let n = basis.n_basis();
        let m = d_aos.len();
        if m == 0 || exchange_scale.abs() < 1.0e-15 {
            return Ok(vec![Matrix64::zeros(n, n); m]);
        }
        let n2 = n * n;
        let chunks = self.balance_chunks();

        let accum = chunks
            .into_par_iter()
            .try_fold(
                || vec![0.0_f64; m * n2],
                |mut acc, chunk| -> Result<Vec<f64>> {
                    for blk in chunk {
                        let same_ij = blk.i == blk.j;
                        let same_kl = blk.k == blk.l;
                        let same_ijkl = blk.i == blk.k && blk.j == blk.l;
                        let w_sym = (if same_ij { 0.5 } else { 1.0 })
                            * (if same_kl { 0.5 } else { 1.0 })
                            * (if same_ijkl { 0.5 } else { 1.0 });
                        let oi = basis.shell_ao_offsets[blk.i];
                        let oj = basis.shell_ao_offsets[blk.j];
                        let ok = basis.shell_ao_offsets[blk.k];
                        let ol = basis.shell_ao_offsets[blk.l];
                        let ni = basis.shells[blk.i].n_functions();
                        let nj = basis.shells[blk.j].n_functions();
                        let nk = basis.shells[blk.k].n_functions();
                        let nl = basis.shells[blk.l].n_functions();
                        let block = &self.data[blk.data_offset..blk.data_offset + blk.data_len];

                        let mut off = 0usize;
                        for a in 0..ni {
                            let ia = oi + a;
                            for b in 0..nj {
                                let jb = oj + b;
                                for c in 0..nk {
                                    let kc = ok + c;
                                    let g_row = &block[off..off + nl];
                                    off += nl;
                                    for (d, &g_raw) in g_row.iter().enumerate() {
                                        let g = g_raw * w_sym;
                                        if g.abs() < 1.0e-18 {
                                            continue;
                                        }
                                        let ld = ol + d;
                                        for (comp, d_ao) in d_aos.iter().enumerate() {
                                            let base = comp * n2;
                                            let d_bd = d_ao[jb * n + ld];
                                            let d_bc = d_ao[jb * n + kc];
                                            let d_ad = d_ao[ia * n + ld];
                                            let d_ac = d_ao[ia * n + kc];
                                            acc[base + ia * n + kc] += g * d_bd;
                                            acc[base + ia * n + ld] += g * d_bc;
                                            acc[base + jb * n + kc] += g * d_ad;
                                            acc[base + jb * n + ld] += g * d_ac;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    Ok(acc)
                },
            )
            .try_reduce(
                || vec![0.0_f64; m * n2],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b.iter()) {
                        *x += *y;
                    }
                    Ok(a)
                },
            )?;

        let factor = -0.5 * exchange_scale;
        let mut outs = Vec::with_capacity(m);
        for comp in 0..m {
            let base = comp * n2;
            let mut mat = Matrix64::zeros(n, n);
            for i in 0..n {
                for j in 0..n {
                    mat.set(
                        i,
                        j,
                        factor * (accum[base + i * n + j] - accum[base + j * n + i]),
                    );
                }
            }
            outs.push(mat);
        }
        Ok(outs)
    }
}

/// Parallel direct fallback for antisymmetric exchange contraction when `EriCache` is unavailable.
pub fn build_k_antisym_direct_batch(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    d_aos: &[&[f64]],
    threshold: f64,
    exchange_scale: f64,
) -> Result<Vec<Matrix64>> {
    let n = basis.n_basis();
    let m = d_aos.len();
    if m == 0 || exchange_scale.abs() < 1.0e-15 {
        return Ok(vec![Matrix64::zeros(n, n); m]);
    }
    let ns = basis.shells.len();
    let n2 = n * n;

    let mut d_shell_max = vec![0.0_f64; ns * ns];
    for si in 0..ns {
        let oi = basis.shell_ao_offsets[si];
        let ni = basis.shells[si].n_functions();
        for sj in 0..ns {
            let oj = basis.shell_ao_offsets[sj];
            let nj = basis.shells[sj].n_functions();
            let mut mx = 0.0_f64;
            for d_ao in d_aos {
                for a in 0..ni {
                    for b in 0..nj {
                        mx = mx.max(d_ao[(oi + a) * n + (oj + b)].abs());
                    }
                }
            }
            d_shell_max[si * ns + sj] = mx;
        }
    }

    let pairs: Vec<(usize, usize)> = (0..ns).flat_map(|i| (0..=i).map(move |j| (i, j))).collect();
    let accum = pairs
        .into_par_iter()
        .try_fold(
            || vec![0.0_f64; m * n2],
            |mut acc, (si, sj)| -> Result<Vec<f64>> {
                let sa = &basis.shells[si];
                let sb = &basis.shells[sj];
                let oi = basis.shell_ao_offsets[si];
                let oj = basis.shell_ao_offsets[sj];
                let ni = sa.n_functions();
                let nj = sb.n_functions();
                let q_ij = schwarz.get(si, sj);
                let w_ij = if si == sj { 0.5 } else { 1.0 };

                for sk in 0..ns {
                    let ok = basis.shell_ao_offsets[sk];
                    let sc = &basis.shells[sk];
                    let nk = sc.n_functions();
                    for sl in 0..=sk {
                        let q_kl = schwarz.get(sk, sl);
                        let d_max = d_shell_max[sj * ns + sl]
                            .max(d_shell_max[si * ns + sl])
                            .max(d_shell_max[sj * ns + sk])
                            .max(d_shell_max[si * ns + sk]);
                        if q_ij * q_kl * d_max < threshold * 1.0e-2 {
                            continue;
                        }
                        let ol = basis.shell_ao_offsets[sl];
                        let sd = &basis.shells[sl];
                        let nl = sd.n_functions();
                        let w_sym = w_ij * (if sk == sl { 0.5 } else { 1.0 });
                        let eri = shell_quartet_eri(sa, sb, sc, sd)?;
                        let stride_c = nl;
                        let stride_b = nk * nl;
                        let stride_a = nj * nk * nl;
                        for a in 0..ni {
                            let ia = oi + a;
                            for b in 0..nj {
                                let jb = oj + b;
                                for c in 0..nk {
                                    let kc = ok + c;
                                    for d in 0..nl {
                                        let g = eri[a * stride_a + b * stride_b + c * stride_c + d]
                                            * w_sym;
                                        if g.abs() < 1.0e-18 {
                                            continue;
                                        }
                                        let ld = ol + d;
                                        for (comp, d_ao) in d_aos.iter().enumerate() {
                                            let base = comp * n2;
                                            let d_bd = d_ao[jb * n + ld];
                                            let d_bc = d_ao[jb * n + kc];
                                            let d_ad = d_ao[ia * n + ld];
                                            let d_ac = d_ao[ia * n + kc];
                                            acc[base + ia * n + kc] += g * d_bd;
                                            acc[base + ia * n + ld] += g * d_bc;
                                            acc[base + jb * n + kc] += g * d_ad;
                                            acc[base + jb * n + ld] += g * d_ac;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                Ok(acc)
            },
        )
        .try_reduce(
            || vec![0.0_f64; m * n2],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    *x += *y;
                }
                Ok(a)
            },
        )?;

    let factor = -0.5 * exchange_scale;
    let mut outs = Vec::with_capacity(m);
    for comp in 0..m {
        let base = comp * n2;
        let mut mat = Matrix64::zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                mat.set(
                    i,
                    j,
                    factor * (accum[base + i * n + j] - accum[base + j * n + i]),
                );
            }
        }
        outs.push(mat);
    }
    Ok(outs)
}

#[inline(always)]
fn matrix_to_row_major(m: &Matrix64, n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n * n);
    for r in 0..n {
        for c in 0..n {
            out.push(m.get(r, c));
        }
    }
    out
}

#[derive(Default)]
struct BlockContractScratch {
    da_ij: Vec<f64>,
    da_kl: Vec<f64>,
    da_ik: Vec<f64>,
    da_il: Vec<f64>,
    da_jk: Vec<f64>,
    da_jl: Vec<f64>,
    ja_ij: Vec<f64>,
    ja_kl: Vec<f64>,
    ka_ik: Vec<f64>,
    ka_il: Vec<f64>,
    ka_jk: Vec<f64>,
    ka_jl: Vec<f64>,
    db_ij: Vec<f64>,
    db_kl: Vec<f64>,
    db_ik: Vec<f64>,
    db_il: Vec<f64>,
    db_jk: Vec<f64>,
    db_jl: Vec<f64>,
    jb_ij: Vec<f64>,
    jb_kl: Vec<f64>,
    kb_ik: Vec<f64>,
    kb_il: Vec<f64>,
    kb_jk: Vec<f64>,
    kb_jl: Vec<f64>,
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn gather_block(
    src: &[f64],
    n: usize,
    r0: usize,
    c0: usize,
    nr: usize,
    nc: usize,
    scale: f64,
    dst: &mut Vec<f64>,
) {
    dst.resize(nr * nc, 0.0);
    for r in 0..nr {
        let s_row = &src[(r0 + r) * n + c0..(r0 + r) * n + c0 + nc];
        let d_row = &mut dst[r * nc..(r + 1) * nc];
        if scale == 1.0 {
            d_row.copy_from_slice(s_row);
        } else {
            for (dv, &sv) in d_row.iter_mut().zip(s_row.iter()) {
                *dv = scale * sv;
            }
        }
    }
}

#[inline(always)]
fn scatter_add_block(
    src: &[f64],
    dst: &mut [f64],
    n: usize,
    r0: usize,
    c0: usize,
    nr: usize,
    nc: usize,
) {
    for r in 0..nr {
        let s_row = &src[r * nc..(r + 1) * nc];
        let d_row = &mut dst[(r0 + r) * n + c0..(r0 + r) * n + c0 + nc];
        for (dv, &sv) in d_row.iter_mut().zip(s_row.iter()) {
            *dv += sv;
        }
    }
}

#[inline(always)]
fn symmetrize_half(half: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for r in 0..n {
        for c in 0..=r {
            let v = half[r * n + c] + half[c * n + r];
            out[r * n + c] = v;
            out[c * n + r] = v;
        }
    }
    out
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn contract_block_generic_j_avx2(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    contract_block_generic_j(block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n, j_half, sc);
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn contract_block_generic_j(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    gather_block(d_data, n, oi, oj, ni, nj, 2.0, &mut sc.da_ij);
    gather_block(d_data, n, ok, ol, nk, nl, 2.0, &mut sc.da_kl);
    sc.ja_ij.resize(ni * nj, 0.0);
    sc.ja_kl.clear();
    sc.ja_kl.resize(nk * nl, 0.0);

    let nkl = nk * nl;
    let mut off = 0usize;
    for a in 0..ni {
        for b in 0..nj {
            let d_ij_ab = sc.da_ij[a * nj + b];
            let mut j_ij_ab = 0.0_f64;
            let g_ab = &block[off..off + nkl];
            off += nkl;
            for ((&g, &d_kl), j_kl) in g_ab.iter().zip(sc.da_kl.iter()).zip(sc.ja_kl.iter_mut()) {
                j_ij_ab += d_kl * g;
                *j_kl += d_ij_ab * g;
            }
            sc.ja_ij[a * nj + b] = j_ij_ab;
        }
    }
    scatter_add_block(&sc.ja_ij, j_half, n, oi, oj, ni, nj);
    scatter_add_block(&sc.ja_kl, j_half, n, ok, ol, nk, nl);
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn contract_block_generic_k(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    k_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    if ni <= 6 && nj <= 6 && nk <= 6 && nl <= 6 {
        let mut d_ik = [0.0_f64; 36];
        let mut d_il = [0.0_f64; 36];
        let mut d_jk = [0.0_f64; 36];
        let mut d_jl = [0.0_f64; 36];
        let mut k_ik = [0.0_f64; 36];
        let mut k_il = [0.0_f64; 36];
        let mut k_jk = [0.0_f64; 36];
        let mut k_jl = [0.0_f64; 36];

        for a in 0..ni {
            let sr = (oi + a) * n;
            for c in 0..nk {
                d_ik[a * nk + c] = d_data[sr + ok + c];
            }
            for d in 0..nl {
                d_il[a * nl + d] = d_data[sr + ol + d];
            }
        }
        for b in 0..nj {
            let sr = (oj + b) * n;
            for c in 0..nk {
                d_jk[b * nk + c] = d_data[sr + ok + c];
            }
            for d in 0..nl {
                d_jl[b * nl + d] = d_data[sr + ol + d];
            }
        }

        let mut off = 0usize;
        for a in 0..ni {
            let ail = a * nl;
            let aik = a * nk;
            for b in 0..nj {
                let bjl = b * nl;
                let bjk = b * nk;
                for c in 0..nk {
                    let g_row = &block[off..off + nl];
                    off += nl;
                    let d_jk_bc = d_jk[bjk + c];
                    let d_ik_ac = d_ik[aik + c];
                    let mut k_ik_ac = 0.0_f64;
                    let mut k_jk_bc = 0.0_f64;
                    for d in 0..nl {
                        let g = g_row[d];
                        k_il[ail + d] += d_jk_bc * g;
                        k_jl[bjl + d] += d_ik_ac * g;
                        k_ik_ac += d_jl[bjl + d] * g;
                        k_jk_bc += d_il[ail + d] * g;
                    }
                    k_ik[aik + c] += k_ik_ac;
                    k_jk[bjk + c] += k_jk_bc;
                }
            }
        }

        for a in 0..ni {
            let dr = (oi + a) * n;
            for c in 0..nk {
                k_half[dr + ok + c] += k_ik[a * nk + c];
            }
            for d in 0..nl {
                k_half[dr + ol + d] += k_il[a * nl + d];
            }
        }
        for b in 0..nj {
            let dr = (oj + b) * n;
            for c in 0..nk {
                k_half[dr + ok + c] += k_jk[b * nk + c];
            }
            for d in 0..nl {
                k_half[dr + ol + d] += k_jl[b * nl + d];
            }
        }
        return;
    }

    gather_block(d_data, n, oi, ok, ni, nk, 1.0, &mut sc.da_ik);
    gather_block(d_data, n, oi, ol, ni, nl, 1.0, &mut sc.da_il);
    gather_block(d_data, n, oj, ok, nj, nk, 1.0, &mut sc.da_jk);
    gather_block(d_data, n, oj, ol, nj, nl, 1.0, &mut sc.da_jl);
    sc.ka_ik.clear();
    sc.ka_ik.resize(ni * nk, 0.0);
    sc.ka_il.clear();
    sc.ka_il.resize(ni * nl, 0.0);
    sc.ka_jk.clear();
    sc.ka_jk.resize(nj * nk, 0.0);
    sc.ka_jl.clear();
    sc.ka_jl.resize(nj * nl, 0.0);

    let mut off = 0usize;
    for a in 0..ni {
        let k_il_row = &mut sc.ka_il[a * nl..(a + 1) * nl];
        let k_ik_row = &mut sc.ka_ik[a * nk..(a + 1) * nk];
        let d_il_row = &sc.da_il[a * nl..(a + 1) * nl];
        let d_ik_row = &sc.da_ik[a * nk..(a + 1) * nk];
        for b in 0..nj {
            let k_jl_row = &mut sc.ka_jl[b * nl..(b + 1) * nl];
            let k_jk_row = &mut sc.ka_jk[b * nk..(b + 1) * nk];
            let d_jl_row = &sc.da_jl[b * nl..(b + 1) * nl];
            let d_jk_row = &sc.da_jk[b * nk..(b + 1) * nk];
            for c in 0..nk {
                let g_row = &block[off..off + nl];
                off += nl;
                let d_jk_bc = d_jk_row[c];
                let d_ik_ac = d_ik_row[c];
                let mut k_ik_ac = 0.0_f64;
                let mut k_jk_bc = 0.0_f64;
                for d in 0..nl {
                    let g = g_row[d];
                    k_il_row[d] += d_jk_bc * g;
                    k_jl_row[d] += d_ik_ac * g;
                    k_ik_ac += d_jl_row[d] * g;
                    k_jk_bc += d_il_row[d] * g;
                }
                k_ik_row[c] += k_ik_ac;
                k_jk_row[c] += k_jk_bc;
            }
        }
    }

    scatter_add_block(&sc.ka_ik, k_half, n, oi, ok, ni, nk);
    scatter_add_block(&sc.ka_il, k_half, n, oi, ol, ni, nl);
    scatter_add_block(&sc.ka_jk, k_half, n, oj, ok, nj, nk);
    scatter_add_block(&sc.ka_jl, k_half, n, oj, ol, nj, nl);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn contract_block_generic_jk_avx2(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
    k_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    contract_block_generic_jk(
        block, ni, nj, nk, nl, oi, oj, ok, ol, d_data, n, j_half, k_half, sc,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn contract_block_generic_jk(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
    k_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    // Zero-overhead inner loop directly over `d_data` / `j_half` / `k_half` when `nl` is small
    // (s/p/d Cartesian/spherical), keeping scratch-based gather/scatter for large shells.
    if ni <= 6 && nj <= 6 && nk <= 6 && nl <= 6 {
        let mut d_ij = [0.0_f64; 36];
        let mut d_kl = [0.0_f64; 36];
        let mut d_ik = [0.0_f64; 36];
        let mut d_il = [0.0_f64; 36];
        let mut d_jk = [0.0_f64; 36];
        let mut d_jl = [0.0_f64; 36];
        let mut j_ij = [0.0_f64; 36];
        let mut j_kl = [0.0_f64; 36];
        let mut k_ik = [0.0_f64; 36];
        let mut k_il = [0.0_f64; 36];
        let mut k_jk = [0.0_f64; 36];
        let mut k_jl = [0.0_f64; 36];

        for a in 0..ni {
            let sr = (oi + a) * n;
            for b in 0..nj {
                d_ij[a * nj + b] = 2.0 * d_data[sr + oj + b];
            }
            for c in 0..nk {
                d_ik[a * nk + c] = d_data[sr + ok + c];
            }
            for d in 0..nl {
                d_il[a * nl + d] = d_data[sr + ol + d];
            }
        }
        for c in 0..nk {
            let sr = (ok + c) * n;
            for d in 0..nl {
                d_kl[c * nl + d] = 2.0 * d_data[sr + ol + d];
            }
        }
        for b in 0..nj {
            let sr = (oj + b) * n;
            for c in 0..nk {
                d_jk[b * nk + c] = d_data[sr + ok + c];
            }
            for d in 0..nl {
                d_jl[b * nl + d] = d_data[sr + ol + d];
            }
        }

        let mut off = 0usize;
        for a in 0..ni {
            let ail = a * nl;
            let aik = a * nk;
            for b in 0..nj {
                let d_ij_ab = d_ij[a * nj + b];
                let bjl = b * nl;
                let bjk = b * nk;
                let mut j_ij_ab = 0.0_f64;
                for c in 0..nk {
                    let g_row = &block[off..off + nl];
                    off += nl;
                    let ckl = c * nl;
                    let d_jk_bc = d_jk[bjk + c];
                    let d_ik_ac = d_ik[aik + c];
                    let mut k_ik_ac = 0.0_f64;
                    let mut k_jk_bc = 0.0_f64;
                    for d in 0..nl {
                        let g = g_row[d];
                        j_ij_ab += d_kl[ckl + d] * g;
                        j_kl[ckl + d] += d_ij_ab * g;
                        k_il[ail + d] += d_jk_bc * g;
                        k_jl[bjl + d] += d_ik_ac * g;
                        k_ik_ac += d_jl[bjl + d] * g;
                        k_jk_bc += d_il[ail + d] * g;
                    }
                    k_ik[aik + c] += k_ik_ac;
                    k_jk[bjk + c] += k_jk_bc;
                }
                j_ij[a * nj + b] = j_ij_ab;
            }
        }

        for a in 0..ni {
            let dr = (oi + a) * n;
            for b in 0..nj {
                j_half[dr + oj + b] += j_ij[a * nj + b];
            }
            for c in 0..nk {
                k_half[dr + ok + c] += k_ik[a * nk + c];
            }
            for d in 0..nl {
                k_half[dr + ol + d] += k_il[a * nl + d];
            }
        }
        for c in 0..nk {
            let dr = (ok + c) * n;
            for d in 0..nl {
                j_half[dr + ol + d] += j_kl[c * nl + d];
            }
        }
        for b in 0..nj {
            let dr = (oj + b) * n;
            for c in 0..nk {
                k_half[dr + ok + c] += k_jk[b * nk + c];
            }
            for d in 0..nl {
                k_half[dr + ol + d] += k_jl[b * nl + d];
            }
        }
        return;
    }

    gather_block(d_data, n, oi, oj, ni, nj, 2.0, &mut sc.da_ij);
    gather_block(d_data, n, ok, ol, nk, nl, 2.0, &mut sc.da_kl);
    gather_block(d_data, n, oi, ok, ni, nk, 1.0, &mut sc.da_ik);
    gather_block(d_data, n, oi, ol, ni, nl, 1.0, &mut sc.da_il);
    gather_block(d_data, n, oj, ok, nj, nk, 1.0, &mut sc.da_jk);
    gather_block(d_data, n, oj, ol, nj, nl, 1.0, &mut sc.da_jl);

    sc.ja_ij.resize(ni * nj, 0.0);
    sc.ja_kl.clear();
    sc.ja_kl.resize(nk * nl, 0.0);
    sc.ka_ik.clear();
    sc.ka_ik.resize(ni * nk, 0.0);
    sc.ka_il.clear();
    sc.ka_il.resize(ni * nl, 0.0);
    sc.ka_jk.clear();
    sc.ka_jk.resize(nj * nk, 0.0);
    sc.ka_jl.clear();
    sc.ka_jl.resize(nj * nl, 0.0);

    let mut off = 0usize;
    for a in 0..ni {
        let k_il_row = &mut sc.ka_il[a * nl..(a + 1) * nl];
        let k_ik_row = &mut sc.ka_ik[a * nk..(a + 1) * nk];
        let d_il_row = &sc.da_il[a * nl..(a + 1) * nl];
        let d_ik_row = &sc.da_ik[a * nk..(a + 1) * nk];
        for b in 0..nj {
            let d_ij_ab = sc.da_ij[a * nj + b];
            let k_jl_row = &mut sc.ka_jl[b * nl..(b + 1) * nl];
            let k_jk_row = &mut sc.ka_jk[b * nk..(b + 1) * nk];
            let d_jl_row = &sc.da_jl[b * nl..(b + 1) * nl];
            let d_jk_row = &sc.da_jk[b * nk..(b + 1) * nk];
            let mut j_ij_ab = 0.0_f64;
            for c in 0..nk {
                let g_row = &block[off..off + nl];
                off += nl;
                let d_kl_row = &sc.da_kl[c * nl..(c + 1) * nl];
                let j_kl_row = &mut sc.ja_kl[c * nl..(c + 1) * nl];
                let d_jk_bc = d_jk_row[c];
                let d_ik_ac = d_ik_row[c];
                let mut k_ik_ac = 0.0_f64;
                let mut k_jk_bc = 0.0_f64;
                for d in 0..nl {
                    let g = g_row[d];
                    j_ij_ab += d_kl_row[d] * g;
                    j_kl_row[d] += d_ij_ab * g;
                    k_il_row[d] += d_jk_bc * g;
                    k_jl_row[d] += d_ik_ac * g;
                    k_ik_ac += d_jl_row[d] * g;
                    k_jk_bc += d_il_row[d] * g;
                }
                k_ik_row[c] += k_ik_ac;
                k_jk_row[c] += k_jk_bc;
            }
            sc.ja_ij[a * nj + b] = j_ij_ab;
        }
    }

    scatter_add_block(&sc.ja_ij, j_half, n, oi, oj, ni, nj);
    scatter_add_block(&sc.ja_kl, j_half, n, ok, ol, nk, nl);
    scatter_add_block(&sc.ka_ik, k_half, n, oi, ok, ni, nk);
    scatter_add_block(&sc.ka_il, k_half, n, oi, ol, ni, nl);
    scatter_add_block(&sc.ka_jk, k_half, n, oj, ok, nj, nk);
    scatter_add_block(&sc.ka_jl, k_half, n, oj, ol, nj, nl);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn contract_block_generic_jk_spin_pair_avx2(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    da: &[f64],
    db: &[f64],
    n: usize,
    ja_half: &mut [f64],
    ka_half: &mut [f64],
    jb_half: &mut [f64],
    kb_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    contract_block_generic_jk_spin_pair(
        block, ni, nj, nk, nl, oi, oj, ok, ol, da, db, n, ja_half, ka_half, jb_half, kb_half, sc,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn contract_block_generic_jk_spin_pair(
    block: &[f64],
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    da: &[f64],
    db: &[f64],
    n: usize,
    ja_half: &mut [f64],
    ka_half: &mut [f64],
    jb_half: &mut [f64],
    kb_half: &mut [f64],
    sc: &mut BlockContractScratch,
) {
    gather_block(da, n, oi, oj, ni, nj, 2.0, &mut sc.da_ij);
    gather_block(da, n, ok, ol, nk, nl, 2.0, &mut sc.da_kl);
    gather_block(da, n, oi, ok, ni, nk, 1.0, &mut sc.da_ik);
    gather_block(da, n, oi, ol, ni, nl, 1.0, &mut sc.da_il);
    gather_block(da, n, oj, ok, nj, nk, 1.0, &mut sc.da_jk);
    gather_block(da, n, oj, ol, nj, nl, 1.0, &mut sc.da_jl);
    gather_block(db, n, oi, oj, ni, nj, 2.0, &mut sc.db_ij);
    gather_block(db, n, ok, ol, nk, nl, 2.0, &mut sc.db_kl);
    gather_block(db, n, oi, ok, ni, nk, 1.0, &mut sc.db_ik);
    gather_block(db, n, oi, ol, ni, nl, 1.0, &mut sc.db_il);
    gather_block(db, n, oj, ok, nj, nk, 1.0, &mut sc.db_jk);
    gather_block(db, n, oj, ol, nj, nl, 1.0, &mut sc.db_jl);

    sc.ja_ij.resize(ni * nj, 0.0);
    sc.ja_kl.clear();
    sc.ja_kl.resize(nk * nl, 0.0);
    sc.ka_ik.clear();
    sc.ka_ik.resize(ni * nk, 0.0);
    sc.ka_il.clear();
    sc.ka_il.resize(ni * nl, 0.0);
    sc.ka_jk.clear();
    sc.ka_jk.resize(nj * nk, 0.0);
    sc.ka_jl.clear();
    sc.ka_jl.resize(nj * nl, 0.0);
    sc.jb_ij.resize(ni * nj, 0.0);
    sc.jb_kl.clear();
    sc.jb_kl.resize(nk * nl, 0.0);
    sc.kb_ik.clear();
    sc.kb_ik.resize(ni * nk, 0.0);
    sc.kb_il.clear();
    sc.kb_il.resize(ni * nl, 0.0);
    sc.kb_jk.clear();
    sc.kb_jk.resize(nj * nk, 0.0);
    sc.kb_jl.clear();
    sc.kb_jl.resize(nj * nl, 0.0);

    let mut off = 0usize;
    for a in 0..ni {
        let ka_il_row = &mut sc.ka_il[a * nl..(a + 1) * nl];
        let ka_ik_row = &mut sc.ka_ik[a * nk..(a + 1) * nk];
        let da_il_row = &sc.da_il[a * nl..(a + 1) * nl];
        let da_ik_row = &sc.da_ik[a * nk..(a + 1) * nk];
        let kb_il_row = &mut sc.kb_il[a * nl..(a + 1) * nl];
        let kb_ik_row = &mut sc.kb_ik[a * nk..(a + 1) * nk];
        let db_il_row = &sc.db_il[a * nl..(a + 1) * nl];
        let db_ik_row = &sc.db_ik[a * nk..(a + 1) * nk];
        for b in 0..nj {
            let da_ij_ab = sc.da_ij[a * nj + b];
            let db_ij_ab = sc.db_ij[a * nj + b];
            let ka_jl_row = &mut sc.ka_jl[b * nl..(b + 1) * nl];
            let ka_jk_row = &mut sc.ka_jk[b * nk..(b + 1) * nk];
            let da_jl_row = &sc.da_jl[b * nl..(b + 1) * nl];
            let da_jk_row = &sc.da_jk[b * nk..(b + 1) * nk];
            let kb_jl_row = &mut sc.kb_jl[b * nl..(b + 1) * nl];
            let kb_jk_row = &mut sc.kb_jk[b * nk..(b + 1) * nk];
            let db_jl_row = &sc.db_jl[b * nl..(b + 1) * nl];
            let db_jk_row = &sc.db_jk[b * nk..(b + 1) * nk];
            let mut ja_ij_ab = 0.0_f64;
            let mut jb_ij_ab = 0.0_f64;
            for c in 0..nk {
                let g_row = &block[off..off + nl];
                off += nl;
                let da_kl_row = &sc.da_kl[c * nl..(c + 1) * nl];
                let ja_kl_row = &mut sc.ja_kl[c * nl..(c + 1) * nl];
                let db_kl_row = &sc.db_kl[c * nl..(c + 1) * nl];
                let jb_kl_row = &mut sc.jb_kl[c * nl..(c + 1) * nl];
                let da_jk_bc = da_jk_row[c];
                let da_ik_ac = da_ik_row[c];
                let db_jk_bc = db_jk_row[c];
                let db_ik_ac = db_ik_row[c];
                let mut ka_ik_ac = 0.0_f64;
                let mut ka_jk_bc = 0.0_f64;
                let mut kb_ik_ac = 0.0_f64;
                let mut kb_jk_bc = 0.0_f64;
                for d in 0..nl {
                    let g = g_row[d];
                    ja_ij_ab += da_kl_row[d] * g;
                    ja_kl_row[d] += da_ij_ab * g;
                    ka_il_row[d] += da_jk_bc * g;
                    ka_jl_row[d] += da_ik_ac * g;
                    ka_ik_ac += da_jl_row[d] * g;
                    ka_jk_bc += da_il_row[d] * g;

                    jb_ij_ab += db_kl_row[d] * g;
                    jb_kl_row[d] += db_ij_ab * g;
                    kb_il_row[d] += db_jk_bc * g;
                    kb_jl_row[d] += db_ik_ac * g;
                    kb_ik_ac += db_jl_row[d] * g;
                    kb_jk_bc += db_il_row[d] * g;
                }
                ka_ik_row[c] += ka_ik_ac;
                ka_jk_row[c] += ka_jk_bc;
                kb_ik_row[c] += kb_ik_ac;
                kb_jk_row[c] += kb_jk_bc;
            }
            sc.ja_ij[a * nj + b] = ja_ij_ab;
            sc.jb_ij[a * nj + b] = jb_ij_ab;
        }
    }

    scatter_add_block(&sc.ja_ij, ja_half, n, oi, oj, ni, nj);
    scatter_add_block(&sc.ja_kl, ja_half, n, ok, ol, nk, nl);
    scatter_add_block(&sc.ka_ik, ka_half, n, oi, ok, ni, nk);
    scatter_add_block(&sc.ka_il, ka_half, n, oi, ol, ni, nl);
    scatter_add_block(&sc.ka_jk, ka_half, n, oj, ok, nj, nk);
    scatter_add_block(&sc.ka_jl, ka_half, n, oj, ol, nj, nl);
    scatter_add_block(&sc.jb_ij, jb_half, n, oi, oj, ni, nj);
    scatter_add_block(&sc.jb_kl, jb_half, n, ok, ol, nk, nl);
    scatter_add_block(&sc.kb_ik, kb_half, n, oi, ok, ni, nk);
    scatter_add_block(&sc.kb_il, kb_half, n, oi, ol, ni, nl);
    scatter_add_block(&sc.kb_jk, kb_half, n, oj, ok, nj, nk);
    scatter_add_block(&sc.kb_jl, kb_half, n, oj, ol, nj, nl);
}

#[allow(clippy::too_many_arguments)]
fn contract_block_boundary_j(
    block: &[f64],
    ij_eq: bool,
    kl_eq: bool,
    ij_kl_eq: bool,
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
) {
    for a in 0..ni {
        let p = oi + a;
        let b_max = if ij_eq { a + 1 } else { nj };
        for b in 0..b_max {
            let q = oj + b;
            let pq = p * (p + 1) / 2 + q;
            let pq_deg = if p == q { 0.5 } else { 2.0 };
            let pq_same_half = if p == q { 0.5 } else { 1.0 };
            let d_pq = d_data[p * n + q];
            for c in 0..nk {
                let r = ok + c;
                let d_max = if kl_eq { c + 1 } else { nl };
                let row_off = ((a * nj + b) * nk + c) * nl;
                for d in 0..d_max {
                    let s = ol + d;
                    let rs = r * (r + 1) / 2 + s;
                    if ij_kl_eq && rs > pq {
                        continue;
                    }
                    let eri = block[row_off + d];
                    let rs_deg = if r == s { 1.0 } else { 2.0 };
                    j_half[p * n + q] += pq_same_half * rs_deg * d_data[r * n + s] * eri;
                    if pq != rs {
                        let rs_same_half = if r == s { 0.5 } else { 1.0 };
                        let pq_d = if p == q { 1.0 } else { 2.0 };
                        j_half[r * n + s] += rs_same_half * pq_d * d_pq * eri;
                    }
                    let _ = pq_deg;
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn contract_block_boundary_k(
    block: &[f64],
    ij_eq: bool,
    kl_eq: bool,
    ij_kl_eq: bool,
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    k_half: &mut [f64],
) {
    for a in 0..ni {
        let p = oi + a;
        let b_max = if ij_eq { a + 1 } else { nj };
        for b in 0..b_max {
            let q = oj + b;
            let pq = p * (p + 1) / 2 + q;
            for c in 0..nk {
                let r = ok + c;
                let d_max = if kl_eq { c + 1 } else { nl };
                let row_off = ((a * nj + b) * nk + c) * nl;
                for d in 0..d_max {
                    let s = ol + d;
                    let rs = r * (r + 1) / 2 + s;
                    if ij_kl_eq && rs > pq {
                        continue;
                    }
                    let eri = block[row_off + d];
                    if eri.abs() < 1.0e-18 {
                        continue;
                    }
                    let half_eri = 0.5 * eri;
                    let tuples = [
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
                        let tup = tuples[idx];
                        if tuples[..idx].contains(&tup) {
                            continue;
                        }
                        let (aa, bb, cc, dd) = tup;
                        k_half[aa * n + cc] += d_data[bb * n + dd] * half_eri;
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn contract_block_boundary_jk(
    block: &[f64],
    ij_eq: bool,
    kl_eq: bool,
    ij_kl_eq: bool,
    ni: usize,
    nj: usize,
    nk: usize,
    nl: usize,
    oi: usize,
    oj: usize,
    ok: usize,
    ol: usize,
    d_data: &[f64],
    n: usize,
    j_half: &mut [f64],
    k_half: &mut [f64],
) {
    for a in 0..ni {
        let p = oi + a;
        let b_max = if ij_eq { a + 1 } else { nj };
        for b in 0..b_max {
            let q = oj + b;
            let pq = p * (p + 1) / 2 + q;
            let pq_d = if p == q { 1.0 } else { 2.0 };
            let pq_same_half = if p == q { 0.5 } else { 1.0 };
            let d_pq = d_data[p * n + q];
            for c in 0..nk {
                let r = ok + c;
                let d_max = if kl_eq { c + 1 } else { nl };
                let row_off = ((a * nj + b) * nk + c) * nl;
                for d in 0..d_max {
                    let s = ol + d;
                    let rs = r * (r + 1) / 2 + s;
                    if ij_kl_eq && rs > pq {
                        continue;
                    }
                    let eri = block[row_off + d];
                    if eri.abs() < 1.0e-18 {
                        continue;
                    }
                    let rs_deg = if r == s { 1.0 } else { 2.0 };
                    j_half[p * n + q] += pq_same_half * rs_deg * d_data[r * n + s] * eri;
                    if pq != rs {
                        let rs_same_half = if r == s { 0.5 } else { 1.0 };
                        j_half[r * n + s] += rs_same_half * pq_d * d_pq * eri;
                    }
                    let half_eri = 0.5 * eri;
                    let tuples = [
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
                        let tup = tuples[idx];
                        if tuples[..idx].contains(&tup) {
                            continue;
                        }
                        let (aa, bb, cc, dd) = tup;
                        k_half[aa * n + cc] += d_data[bb * n + dd] * half_eri;
                    }
                }
            }
        }
    }
}

/// Filter specifying which shell quartets are already resident in a [`SemiDirectEriCache`].
#[derive(Debug, Clone, Copy)]
pub struct SemiDirectFilter {
    pub cutoff_score: u64,
    pub boundary_ij: usize,
    pub boundary_kl: usize,
}

impl SemiDirectFilter {
    #[inline(always)]
    #[must_use]
    pub fn is_cached(&self, score: u64, ij: usize, kl: usize) -> bool {
        score > self.cutoff_score
            || (score == self.cutoff_score && (ij, kl) < (self.boundary_ij, self.boundary_kl))
    }
}

/// Estimated evaluation cost per stored byte (higher = better ROI to cache in RAM).
#[inline(always)]
fn quartet_cost_per_byte_score(basis: &BasisSet, i: usize, j: usize, k: usize, l: usize) -> u64 {
    let sa = &basis.shells[i];
    let sb = &basis.shells[j];
    let sc = &basis.shells[k];
    let sd = &basis.shells[l];
    let prims =
        (sa.primitives.len() * sb.primitives.len() * sc.primitives.len() * sd.primitives.len())
            as u64;
    let l_tot = (sa.angular_momentum.0
        + sb.angular_momentum.0
        + sc.angular_momentum.0
        + sd.angular_momentum.0) as u64;
    let n_out = (sa.n_functions() * sb.n_functions() * sc.n_functions() * sd.n_functions()) as u64;
    let bytes = n_out
        .saturating_mul(8)
        .saturating_add(std::mem::size_of::<CachedQuartetBlock>() as u64);
    prims.saturating_mul(l_tot + 1).saturating_mul(1024) / bytes.max(1)
}

/// Outcome of attempting to build a full or semi-direct ERI cache within `budget_bytes`.
pub enum EriCacheMode {
    Full(InCoreEriCache),
    SemiDirect(SemiDirectEriCache),
    Disabled {
        needed_bytes: u64,
        budget_bytes: u64,
    },
}

/// Semi-direct ERI cache storing the highest `(eval_cost / byte)` unique shell quartets up to
/// `budget_bytes`; remaining quartets are evaluated directly each SCF cycle using [`SemiDirectFilter`].
#[derive(Debug, Clone)]
pub struct SemiDirectEriCache {
    pub cached: InCoreEriCache,
    pub filter: SemiDirectFilter,
    pub total_surviving_quartets: u64,
    pub total_needed_bytes: u64,
    pub budget_bytes: u64,
    pub est_saved_cost_fraction: f64,
}

impl SemiDirectEriCache {
    /// Contract $J$ and $K$ from cached blocks plus the uncached direct residual.
    #[allow(clippy::too_many_arguments)]
    pub fn contract_jk(
        &self,
        basis: &BasisSet,
        schwarz: &SchwarzMatrix,
        density: &Matrix64,
        eri_threshold: f64,
        omega: Option<f64>,
        compute_j: bool,
        compute_k: bool,
    ) -> Result<(Matrix64, Matrix64)> {
        let n = basis.n_basis();
        let (mut j_mat, mut k_mat) = if compute_j && compute_k {
            self.cached.contract_jk(basis, density)?
        } else if compute_j {
            (
                self.cached.contract_j(basis, density)?,
                Matrix64::zeros(n, n),
            )
        } else if compute_k {
            self.cached.contract_jk(basis, density)?
        } else {
            return Ok((Matrix64::zeros(n, n), Matrix64::zeros(n, n)));
        };
        let (dj, dk) = build_jk_direct_screened_filtered(
            basis,
            schwarz,
            density,
            eri_threshold,
            omega,
            compute_j,
            compute_k,
            Some(self.filter),
        )?;
        if compute_j {
            for r in 0..n {
                for c in 0..n {
                    j_mat.set(r, c, j_mat.get(r, c) + dj.get(r, c));
                }
            }
        }
        if compute_k {
            for r in 0..n {
                for c in 0..n {
                    k_mat.set(r, c, k_mat.get(r, c) + dk.get(r, c));
                }
            }
        }
        Ok((j_mat, k_mat))
    }

    /// Build a full cache if it fits, else a semi-direct cache of highest `(eval_cost / byte)`
    /// quartets up to `budget_bytes`, using a single preallocated data buffer (no double-buffering).
    pub fn try_build_mode(
        basis: &BasisSet,
        schwarz: &SchwarzMatrix,
        eri_threshold: f64,
        omega: Option<f64>,
        budget_bytes: u64,
    ) -> Result<EriCacheMode> {
        let env_disabled = std::env::var("OPENQC_ERI_CACHE").ok().as_deref() == Some("0");
        if env_disabled || budget_bytes == 0 {
            quantum_types::stage_timers::record_eri_cache_decision(0, budget_bytes);
            return Ok(EriCacheMode::Disabled {
                needed_bytes: 0,
                budget_bytes,
            });
        }
        let allow_semi = std::env::var("OPENQC_SEMI_DIRECT_ERI").ok().as_deref() != Some("0");

        let ns = basis.shells.len();
        let n_pairs = ns * (ns + 1) / 2;
        let total_8fold = (n_pairs * (n_pairs + 1) / 2) as u64;
        let block_meta_bytes = std::mem::size_of::<CachedQuartetBlock>() as u64;

        let mut sig_pairs: Vec<(usize, usize, usize, f64, u64)> = Vec::new();
        for i in 0..ns {
            let ni = basis.shells[i].n_functions() as u64;
            for (j, sj) in basis.shells.iter().enumerate().take(i + 1) {
                let q_ij = schwarz.get(i, j);
                if q_ij * schwarz.max_q >= eri_threshold {
                    let nj = sj.n_functions() as u64;
                    let ij = i * (i + 1) / 2 + j;
                    sig_pairs.push((i, j, ij, q_ij, ni * nj));
                }
            }
        }
        sig_pairs.sort_by(|a, b| b.3.total_cmp(&a.3));

        // Zero-allocation parallel histogram of (count, bytes, work_est) by cost/byte score.
        let (total_q, total_bytes, hist): (
            u64,
            u64,
            std::collections::BTreeMap<u64, (u64, u64, u64)>,
        ) = (0..sig_pairs.len())
            .into_par_iter()
            .map(|a| {
                let (i0, j0, ij0, q_ij, nf_ij) = sig_pairs[a];
                let mut loc_q = 0_u64;
                let mut loc_b = 0_u64;
                let mut loc_h: std::collections::BTreeMap<u64, (u64, u64, u64)> =
                    std::collections::BTreeMap::new();
                for &(k0, l0, kl0, q_kl, nf_kl) in &sig_pairs[a..] {
                    if q_ij * q_kl < eri_threshold {
                        break;
                    }
                    let (i, j, k, l) = if ij0 >= kl0 {
                        (i0, j0, k0, l0)
                    } else {
                        (k0, l0, i0, j0)
                    };
                    let nf = nf_ij.saturating_mul(nf_kl);
                    let bytes = nf.saturating_mul(8).saturating_add(block_meta_bytes);
                    let score = quartet_cost_per_byte_score(basis, i, j, k, l);
                    let work = score.saturating_mul(bytes);
                    loc_q += 1;
                    loc_b = loc_b.saturating_add(bytes);
                    let e = loc_h.entry(score).or_insert((0, 0, 0));
                    e.0 += 1;
                    e.1 = e.1.saturating_add(bytes);
                    e.2 = e.2.saturating_add(work);
                }
                (loc_q, loc_b, loc_h)
            })
            .reduce(
                || (0, 0, std::collections::BTreeMap::new()),
                |(qa, ba, mut ha), (qb, bb, hb)| {
                    for (k, v) in hb {
                        let e = ha.entry(k).or_insert((0, 0, 0));
                        e.0 += v.0;
                        e.1 = e.1.saturating_add(v.1);
                        e.2 = e.2.saturating_add(v.2);
                    }
                    (qa + qb, ba.saturating_add(bb), ha)
                },
            );

        quantum_types::stage_timers::record_eri_cache_decision(total_bytes, budget_bytes);
        if total_bytes <= budget_bytes {
            return match InCoreEriCache::try_build(
                basis,
                schwarz,
                eri_threshold,
                omega,
                budget_bytes,
            )? {
                EriCacheOutcome::Cached(c) => Ok(EriCacheMode::Full(c)),
                EriCacheOutcome::Disabled {
                    needed_bytes,
                    budget_bytes,
                } => Ok(EriCacheMode::Disabled {
                    needed_bytes,
                    budget_bytes,
                }),
            };
        }
        if !allow_semi || total_q == 0 {
            return Ok(EriCacheMode::Disabled {
                needed_bytes: total_bytes,
                budget_bytes,
            });
        }

        // Select highest cost/byte buckets fitting inside budget_bytes.
        let total_work: u64 = hist.values().map(|v| v.2).sum();
        let mut rem_bytes = budget_bytes;
        let mut cutoff_score = u64::MAX;
        let mut full_above_bytes = 0_u64;
        let mut full_above_work = 0_u64;
        let mut need_partial_bucket = false;
        for (&score, &(_cnt, b, w)) in hist.iter().rev() {
            if b <= rem_bytes {
                cutoff_score = score;
                rem_bytes = rem_bytes.saturating_sub(b);
                full_above_bytes = full_above_bytes.saturating_add(b);
                full_above_work = full_above_work.saturating_add(w);
            } else {
                cutoff_score = score;
                need_partial_bucket = rem_bytes > 0;
                break;
            }
        }
        if full_above_bytes == 0 && !need_partial_bucket {
            return Ok(EriCacheMode::Disabled {
                needed_bytes: total_bytes,
                budget_bytes,
            });
        }

        // Find exact (boundary_ij, boundary_kl) for the single partial tie bucket (if any).
        let (boundary_ij, boundary_kl) = if need_partial_bucket {
            let mut ties: Vec<(usize, usize, u64)> = Vec::new();
            for a in 0..sig_pairs.len() {
                let (i0, j0, ij0, q_ij, nf_ij) = sig_pairs[a];
                for &(k0, l0, kl0, q_kl, nf_kl) in &sig_pairs[a..] {
                    if q_ij * q_kl < eri_threshold {
                        break;
                    }
                    let (i, j, ij, k, l, kl) = if ij0 >= kl0 {
                        (i0, j0, ij0, k0, l0, kl0)
                    } else {
                        (k0, l0, kl0, i0, j0, ij0)
                    };
                    if quartet_cost_per_byte_score(basis, i, j, k, l) == cutoff_score {
                        let bytes = nf_ij
                            .saturating_mul(nf_kl)
                            .saturating_mul(8)
                            .saturating_add(block_meta_bytes);
                        ties.push((ij, kl, bytes));
                    }
                }
            }
            ties.sort_unstable_by_key(|&(ij, kl, _)| (ij, kl));
            let mut acc = 0_u64;
            let mut bkey = (usize::MAX, usize::MAX);
            for (ij, kl, bytes) in ties {
                if acc.saturating_add(bytes) <= rem_bytes {
                    acc = acc.saturating_add(bytes);
                } else {
                    bkey = (ij, kl);
                    break;
                }
            }
            bkey
        } else {
            // Strictly keep score > cutoff_score if we didn't include the tie bucket.
            (0, 0)
        };
        let filter = SemiDirectFilter {
            cutoff_score,
            boundary_ij,
            boundary_kl,
        };

        // Build exact quartet list for the cached subset only.
        let mut quartets: Vec<(usize, usize, usize, usize)> = Vec::new();
        let mut total_f64: u64 = 0;
        let mut cached_work: u64 = 0;
        for a in 0..sig_pairs.len() {
            let (i0, j0, ij0, q_ij, nf_ij) = sig_pairs[a];
            for &(k0, l0, kl0, q_kl, nf_kl) in &sig_pairs[a..] {
                if q_ij * q_kl < eri_threshold {
                    break;
                }
                let (i, j, ij, k, l, kl) = if ij0 >= kl0 {
                    (i0, j0, ij0, k0, l0, kl0)
                } else {
                    (k0, l0, kl0, i0, j0, ij0)
                };
                let score = quartet_cost_per_byte_score(basis, i, j, k, l);
                if filter.is_cached(score, ij, kl) {
                    let nf = nf_ij.saturating_mul(nf_kl);
                    quartets.push((i, j, k, l));
                    total_f64 = total_f64.saturating_add(nf);
                    cached_work =
                        cached_work.saturating_add(score.saturating_mul(nf * 8 + block_meta_bytes));
                }
            }
        }
        if quartets.is_empty() {
            return Ok(EriCacheMode::Disabled {
                needed_bytes: total_bytes,
                budget_bytes,
            });
        }

        let _stage = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::EriCacheBuild,
        );
        let t0 = std::time::Instant::now();
        let mut blocks = Vec::with_capacity(quartets.len());
        let mut off = 0usize;
        for &(i, j, k, l) in &quartets {
            let len = basis.shells[i].n_functions()
                * basis.shells[j].n_functions()
                * basis.shells[k].n_functions()
                * basis.shells[l].n_functions();
            blocks.push(CachedQuartetBlock {
                i,
                j,
                k,
                l,
                data_offset: off,
                data_len: len,
            });
            off += len;
        }
        let mut data = vec![0.0_f64; total_f64 as usize];
        // Split data buffer into disjoint mutable slices per chunk: ZERO double-buffering!
        let chunk_sz = (blocks.len() / (rayon::current_num_threads() * 16).max(1)).clamp(64, 1024);
        let mut slice_jobs: Vec<(&[CachedQuartetBlock], &mut [f64], usize)> = Vec::new();
        let mut rem_data = data.as_mut_slice();
        for blk_chunk in blocks.chunks(chunk_sz) {
            let start_off = blk_chunk[0].data_offset;
            let end_blk = blk_chunk[blk_chunk.len() - 1];
            let chunk_len = end_blk.data_offset + end_blk.data_len - start_off;
            let (head, tail) = rem_data.split_at_mut(chunk_len);
            slice_jobs.push((blk_chunk, head, start_off));
            rem_data = tail;
        }
        let pair_table = ShellPairTable::build(basis);
        let hb = quantum_types::heartbeat::StageHeartbeat::start(
            "Semi-direct ERI cache build",
            Some(slice_jobs.len() as u64),
            &format!(
                "{} quartets, {:.2} GB / {:.2} GB",
                quartets.len(),
                (total_f64 * 8 + quartets.len() as u64 * block_meta_bytes) as f64 / 1.073_741_824e9,
                total_bytes as f64 / 1.073_741_824e9
            ),
        );
        slice_jobs.into_par_iter().try_for_each(
            |(blk_chunk, dst_slice, base_off)| -> Result<()> {
                let _busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::EriCacheBuild,
                );
                let mut scratch = EriScratch::default();
                for blk in blk_chunk {
                    quantum_types::check_cancelled(None)?;
                    let eri = shell_quartet_from_pairs_into(
                        &basis.shells[blk.i],
                        &basis.shells[blk.j],
                        &basis.shells[blk.k],
                        &basis.shells[blk.l],
                        pair_table.get(blk.i, blk.j),
                        pair_table.get(blk.k, blk.l),
                        omega,
                        &mut scratch,
                    )?;
                    let rel = blk.data_offset - base_off;
                    dst_slice[rel..rel + blk.data_len].copy_from_slice(eri);
                }
                hb.inc(1);
                Ok(())
            },
        )?;
        let build_ns = t0.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64;
        let build_secs = build_ns as f64 / 1.0e9;
        let bytes_used = (blocks.len() * std::mem::size_of::<CachedQuartetBlock>()
            + data.len() * std::mem::size_of::<f64>()) as u64;
        let saved_frac = if total_work > 0 {
            (cached_work as f64 / total_work as f64).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let _ = full_above_work;
        quantum_types::stage_timers::record_eri_cache(bytes_used, build_ns);
        quantum_types::stage_timers::record_eri_cache_integrals(data.len() as u64);
        hb.finish(&format!(
            "cached {:.1}% quartets ({:.1}% bytes, {:.2}/{:.2} GB) in {:.2} s",
            100.0 * quartets.len() as f64 / total_q as f64,
            100.0 * bytes_used as f64 / total_bytes as f64,
            bytes_used as f64 / 1.073_741_824e9,
            total_bytes as f64 / 1.073_741_824e9,
            build_secs
        ));

        Ok(EriCacheMode::SemiDirect(Self {
            cached: InCoreEriCache {
                blocks,
                data,
                total_8fold,
                screened: total_8fold.saturating_sub(total_q),
                computed: quartets.len() as u64,
                bytes_used,
                build_secs,
            },
            filter,
            total_surviving_quartets: total_q,
            total_needed_bytes: total_bytes,
            budget_bytes,
            est_saved_cost_fraction: saved_frac,
        }))
    }
}

/// Build an [`EriCacheMode`] (`Full`, `SemiDirect`, or `Disabled`) within `budget_bytes`.
pub fn try_build_eri_cache_mode(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_threshold: f64,
    omega: Option<f64>,
    budget_bytes: Option<u64>,
) -> Result<EriCacheMode> {
    let Some(budget) = budget_bytes else {
        return Ok(EriCacheMode::Disabled {
            needed_bytes: 0,
            budget_bytes: 0,
        });
    };
    let mode = SemiDirectEriCache::try_build_mode(basis, schwarz, eri_threshold, omega, budget)?;
    if let EriCacheMode::SemiDirect(ref sd) = mode {
        eprintln!(
            "Semi-direct ERI cache: cached {:.1}% quartets ({:.1}% bytes, {:.2}/{:.2} GB, est {:.0}% eval work) in {:.2} s; remaining quartets direct",
            100.0 * sd.cached.computed as f64 / sd.total_surviving_quartets.max(1) as f64,
            100.0 * sd.cached.bytes_used as f64 / sd.total_needed_bytes.max(1) as f64,
            sd.cached.bytes_used as f64 / 1.073_741_824e9,
            sd.total_needed_bytes as f64 / 1.073_741_824e9,
            100.0 * sd.est_saved_cost_fraction,
            sd.cached.build_secs
        );
    }
    Ok(mode)
}

/// Try to build an [`InCoreEriCache`] within `budget_bytes`. When `budget_bytes` is `None` or
/// smaller than the estimated cache size, records `"ERI cache disabled: needs X, budget Y"` and
/// returns `Ok(None)` so the caller falls back to direct J/K.
pub fn try_build_eri_cache(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_threshold: f64,
    omega: Option<f64>,
    budget_bytes: Option<u64>,
) -> Result<Option<InCoreEriCache>> {
    let Some(budget) = budget_bytes else {
        return Ok(None);
    };
    let hb = quantum_types::heartbeat::StageHeartbeat::start(
        "ERI cache estimate",
        None,
        &format!("budget {:.1} MB", budget as f64 / (1024.0 * 1024.0)),
    );
    match InCoreEriCache::try_build(basis, schwarz, eri_threshold, omega, budget)? {
        EriCacheOutcome::Cached(cache) => {
            hb.finish(&format!(
                "cached {:.1} MB",
                cache.bytes_used as f64 / (1024.0 * 1024.0)
            ));
            Ok(Some(cache))
        }
        EriCacheOutcome::Disabled {
            needed_bytes,
            budget_bytes,
        } => {
            quantum_types::stage_timers::record_eri_cache_disabled(needed_bytes, budget_bytes);
            let msg = format!(
                "disabled: needs {:.2} MB > budget {:.2} MB (direct SCF)",
                needed_bytes as f64 / (1024.0 * 1024.0),
                budget_bytes as f64 / (1024.0 * 1024.0)
            );
            hb.finish(&msg);
            eprintln!("ERI cache disabled: needs {needed_bytes}, budget {budget_bytes}");
            Ok(None)
        }
    }
}

/// Execute one shell-quartet evaluation through the active (AVX2/FMA when enabled) ERI kernel
/// for runtime diagnostics probing.
pub fn probe_avx2_eri_kernel(iters: usize) -> f64 {
    use basis_sets::{AngularMomentum, BasisConvention, ContractedShell, PrimitiveGaussian};
    use quantum_types::Bohr3;
    let s1 = ContractedShell {
        atom_index: 0,
        center_bohr: Bohr3([0.0, 0.0, 0.0]),
        angular_momentum: AngularMomentum(1),
        is_spherical: false,
        primitives: vec![
            PrimitiveGaussian {
                exponent: 2.9412494,
                coefficient: 0.15591627,
            },
            PrimitiveGaussian {
                exponent: 0.6834831,
                coefficient: 0.60768372,
            },
            PrimitiveGaussian {
                exponent: 0.2222899,
                coefficient: 0.39195739,
            },
        ],
    };
    let s2 = ContractedShell {
        atom_index: 1,
        center_bohr: Bohr3([0.0, 0.0, 1.8]),
        angular_momentum: AngularMomentum(1),
        is_spherical: false,
        primitives: s1.primitives.clone(),
    };
    let basis = BasisSet::from_shells("probe", BasisConvention::Cartesian, vec![s1, s2])
        .expect("probe basis");
    let pair_table = ShellPairTable::build(&basis);
    let mut scratch = EriScratch::default();
    let mut acc = 0.0_f64;
    for k in 0..iters {
        let (a, b) = (1usize, 0usize);
        let (c, d) = if (k & 1) == 0 { (1, 0) } else { (1, 1) };
        let blk = shell_quartet_from_pairs_into(
            &basis.shells[a],
            &basis.shells[b],
            &basis.shells[c],
            &basis.shells[d],
            pair_table.get(a, b),
            pair_table.get(c, d),
            None,
            &mut scratch,
        )
        .expect("probe eri");
        acc += blk[0];
    }
    acc
}

#[cfg(test)]
mod step_j_tests {
    use super::*;
    use molecule_model::{Atom, Molecule};
    use quantum_types::{Charge, Element, SpinMultiplicity};
    use std::collections::BTreeMap;

    fn mol_from_angstrom_mult(atoms: &[(&str, f64, f64, f64)], mult: u16) -> Molecule {
        let mut out = Vec::with_capacity(atoms.len());
        for &(sym, x, y, z) in atoms {
            let el = Element::from_symbol(sym).expect("el");
            out.push(Atom::from_angstrom(el, [x, y, z]));
        }
        Molecule::new("test", out, Charge(0), SpinMultiplicity(mult)).expect("mol")
    }

    fn mol_from_angstrom(atoms: &[(&str, f64, f64, f64)]) -> Molecule {
        mol_from_angstrom_mult(atoms, 1)
    }

    #[test]
    fn profile_eri_classes() {
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396200, 0.0),
            ("C", 1.209145, 0.698100, 0.0),
            ("C", 1.209145, -0.698100, 0.0),
            ("C", 0.000000, -1.396200, 0.0),
            ("C", -1.209145, -0.698100, 0.0),
            ("C", -1.209145, 0.698100, 0.0),
            ("H", 0.000000, 2.479200, 0.0),
            ("H", 2.147050, 1.239600, 0.0),
            ("H", 2.147050, -1.239600, 0.0),
            ("H", 0.000000, -2.479200, 0.0),
            ("H", -2.147050, -1.239600, 0.0),
            ("H", -2.147050, 1.239600, 0.0),
        ]);
        let glycine = mol_from_angstrom(&[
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
        ]);

        for (label, mol) in [("benzene", &benzene), ("glycine", &glycine)] {
            let basis = basis_sets::load_builtin_basis("6-31G(d)", mol, None).expect("basis");
            let schwarz = SchwarzMatrix::compute(&basis).expect("schwarz");
            let pair_table = ShellPairTable::build(&basis);
            let n_shells = basis.shells.len();
            let mut stats: BTreeMap<[u8; 4], (usize, f64)> = BTreeMap::new();
            let mut scratch = EriScratch::default();
            let mut sum_acc = 0.0;
            for i in 0..n_shells {
                for j in 0..=i {
                    let ij = i * (i + 1) / 2 + j;
                    for k in 0..n_shells {
                        for l in 0..=k {
                            let kl = k * (k + 1) / 2 + l;
                            if ij < kl || schwarz.get(i, j) * schwarz.get(k, l) < 1.0e-12 {
                                continue;
                            }
                            let mut am = [
                                basis.shells[i].angular_momentum.0,
                                basis.shells[j].angular_momentum.0,
                                basis.shells[k].angular_momentum.0,
                                basis.shells[l].angular_momentum.0,
                            ];
                            if am[0] < am[1] {
                                am.swap(0, 1);
                            }
                            if am[2] < am[3] {
                                am.swap(2, 3);
                            }
                            if (am[0], am[1]) < (am[2], am[3]) {
                                am.swap(0, 2);
                                am.swap(1, 3);
                            }
                            let t0 = std::time::Instant::now();
                            let block = shell_quartet_from_pairs_into(
                                &basis.shells[i],
                                &basis.shells[j],
                                &basis.shells[k],
                                &basis.shells[l],
                                pair_table.get(i, j),
                                pair_table.get(k, l),
                                None,
                                &mut scratch,
                            )
                            .expect("eri");
                            let us = t0.elapsed().as_nanos() as f64 / 1000.0;
                            sum_acc += block[0];
                            let entry = stats.entry(am).or_insert((0, 0.0));
                            entry.0 += 1;
                            entry.1 += us;
                        }
                    }
                }
            }
            std::hint::black_box(sum_acc);
            eprintln!("=== ERI class profile: {label} 6-31G(d) ===");
            let mut tot_cnt = 0;
            let mut tot_us = 0.0;
            for (am, (cnt, us)) in stats {
                tot_cnt += cnt;
                tot_us += us;
                eprintln!(
                    "  ({}{}{}{}): {:>7} quartets | {:>8.2} ms | {:>6.3} us/quartet",
                    am[0],
                    am[1],
                    am[2],
                    am[3],
                    cnt,
                    us / 1000.0,
                    us / cnt as f64
                );
            }
            eprintln!(
                "  TOTAL: {tot_cnt} quartets | {:.2} ms | {:.3} us/quartet",
                tot_us / 1000.0,
                tot_us / tot_cnt as f64
            );
        }
    }

    #[test]
    fn eri_new_vs_old_kernel_parity() {
        let water = mol_from_angstrom(&[
            ("O", 0.0, 0.0, 0.1173),
            ("H", 0.0, 0.7572, -0.4692),
            ("H", 0.0, -0.7572, -0.4692),
        ]);
        let ch3 = mol_from_angstrom_mult(
            &[
                ("C", 0.0, 0.0, 0.0),
                ("H", 1.079, 0.0, 0.0),
                ("H", -0.5395, 0.934441, 0.0),
                ("H", -0.5395, -0.934441, 0.0),
            ],
            2,
        );
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396200, 0.0),
            ("C", 1.209145, 0.698100, 0.0),
            ("C", 1.209145, -0.698100, 0.0),
            ("C", 0.000000, -1.396200, 0.0),
            ("C", -1.209145, -0.698100, 0.0),
            ("C", -1.209145, 0.698100, 0.0),
            ("H", 0.000000, 2.479200, 0.0),
            ("H", 2.147050, 1.239600, 0.0),
            ("H", 2.147050, -1.239600, 0.0),
            ("H", 0.000000, -2.479200, 0.0),
            ("H", -2.147050, -1.239600, 0.0),
            ("H", -2.147050, 1.239600, 0.0),
        ]);
        for (label, mol) in [("water", &water), ("ch3", &ch3), ("benzene", &benzene)] {
            let basis = basis_sets::load_builtin_basis("6-31G(d)", mol, None).expect("basis");
            let pair_table = ShellPairTable::build(&basis);
            let ns = basis.shells.len();
            let mut scratch_new = EriScratch::default();
            let mut scratch_ref = EriScratch::default();
            let step = if ns > 12 { 3 } else { 1 };
            for omega in [None, Some(0.3)] {
                let mut max_diff = 0.0_f64;
                for i in (0..ns).step_by(step) {
                    for j in (0..=i).step_by(step) {
                        for k in (0..=i).step_by(step) {
                            for l in (0..=k).step_by(step) {
                                let b_new = shell_quartet_from_pairs_into(
                                    &basis.shells[i],
                                    &basis.shells[j],
                                    &basis.shells[k],
                                    &basis.shells[l],
                                    pair_table.get(i, j),
                                    pair_table.get(k, l),
                                    omega,
                                    &mut scratch_new,
                                )
                                .expect("new")
                                .to_vec();
                                let b_gen = shell_quartet_from_pairs_into_generic(
                                    &basis.shells[i],
                                    &basis.shells[j],
                                    &basis.shells[k],
                                    &basis.shells[l],
                                    pair_table.get(i, j),
                                    pair_table.get(k, l),
                                    omega,
                                    &mut scratch_new,
                                )
                                .expect("generic")
                                .to_vec();
                                let b_ref = shell_quartet_eri_omega_into(
                                    &basis.shells[i],
                                    &basis.shells[j],
                                    &basis.shells[k],
                                    &basis.shells[l],
                                    omega,
                                    &mut scratch_ref,
                                )
                                .expect("ref");
                                for ((&vn, &vr), &vg) in
                                    b_new.iter().zip(b_ref.iter()).zip(b_gen.iter())
                                {
                                    max_diff = max_diff.max((vn - vr).abs());
                                    let scale = vg.abs().max(1.0);
                                    assert!(
                                        (vn - vg).abs() <= 1.0e-12 * scale,
                                        "{label} AVX2 vs generic parity ({i},{j}|{k},{l}): {vn} vs {vg}"
                                    );
                                }
                            }
                        }
                    }
                }
                assert!(
                    max_diff <= 1.0e-13,
                    "{label} (omega={omega:?}): new vs ref max_diff = {max_diff:.3e} > 1e-13"
                );
            }
        }
    }

    fn max_rel_diff(a: &Matrix64, b: &Matrix64) -> f64 {
        let mut max_err = 0.0_f64;
        let mut max_ref = 0.0_f64;
        let n = a.nrows();
        for r in 0..n {
            for c in 0..n {
                let va = a.get(r, c);
                let vb = b.get(r, c);
                max_err = max_err.max((va - vb).abs());
                max_ref = max_ref.max(vb.abs());
            }
        }
        max_err / max_ref.max(1.0)
    }

    fn synth_sym_density(n: usize, seed: f64) -> Matrix64 {
        let mut m = Matrix64::zeros(n, n);
        for r in 0..n {
            for c in 0..=r {
                let v = ((r * 17 + c * 31) as f64 * 0.13 + seed).sin() * 0.25;
                m.set(r, c, v);
                m.set(c, r, v);
            }
        }
        m
    }

    #[test]
    fn step_x_cached_jk_contraction_parity() {
        let water = mol_from_angstrom(&[
            ("O", 0.0, 0.0, 0.117297),
            ("H", 0.0, 0.757200, -0.469169),
            ("H", 0.0, -0.757200, -0.469169),
        ]);
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396000, 0.0),
            ("C", 1.208971, 0.698000, 0.0),
            ("C", 1.208971, -0.698000, 0.0),
            ("C", 0.000000, -1.396000, 0.0),
            ("C", -1.208971, -0.698000, 0.0),
            ("C", -1.208971, 0.698000, 0.0),
            ("H", 0.000000, 2.482000, 0.0),
            ("H", 2.149475, 1.241000, 0.0),
            ("H", 2.149475, -1.241000, 0.0),
            ("H", 0.000000, -2.482000, 0.0),
            ("H", -2.149475, -1.241000, 0.0),
            ("H", -2.149475, 1.241000, 0.0),
        ]);
        let ch3 = mol_from_angstrom_mult(
            &[
                ("C", 0.0, 0.0, 0.0),
                ("H", 1.079, 0.0, 0.0),
                ("H", -0.5395, 0.9344, 0.0),
                ("H", -0.5395, -0.9344, 0.0),
            ],
            2,
        );
        let glycine = mol_from_angstrom(&[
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
        ]);
        for (label, mol, basis_name) in [
            ("water", &water, "6-31G(d)"),
            ("benzene", &benzene, "STO-3G"),
            ("ch3", &ch3, "6-31G(d)"),
            ("glycine", &glycine, "STO-3G"),
        ] {
            let basis = basis_sets::load_builtin_basis(basis_name, mol, None).expect("basis");
            let schwarz = SchwarzMatrix::compute(&basis).expect("schwarz");
            let n = basis.n_basis();
            let pa = synth_sym_density(n, 0.37);
            let pb = synth_sym_density(n, 1.19);
            for omega in [None, Some(0.2)] {
                let cache = try_build_eri_cache(&basis, &schwarz, 1.0e-12, omega, Some(1 << 29))
                    .expect("cache build")
                    .expect("cache fits");
                let (j_ref_a, k_ref_a) = cache.contract_jk_reference(&basis, &pa).expect("ref a");
                let (j_ref_b, k_ref_b) = cache.contract_jk_reference(&basis, &pb).expect("ref b");
                let (j_new_a, k_new_a) = cache.contract_jk(&basis, &pa).expect("new a");
                let j_only_a = cache.contract_j(&basis, &pa).expect("j only a");
                let (ja_sp, ka_sp, jb_sp, kb_sp) = cache
                    .contract_jk_spin_pair(&basis, &pa, &pb)
                    .expect("spin pair");
                for (tag, err) in [
                    ("contract_jk J", max_rel_diff(&j_new_a, &j_ref_a)),
                    ("contract_jk K", max_rel_diff(&k_new_a, &k_ref_a)),
                    ("contract_j J", max_rel_diff(&j_only_a, &j_ref_a)),
                    ("spin_pair Ja", max_rel_diff(&ja_sp, &j_ref_a)),
                    ("spin_pair Ka", max_rel_diff(&ka_sp, &k_ref_a)),
                    ("spin_pair Jb", max_rel_diff(&jb_sp, &j_ref_b)),
                    ("spin_pair Kb", max_rel_diff(&kb_sp, &k_ref_b)),
                ] {
                    assert!(
                        err <= 1.0e-12,
                        "{label} (omega={omega:?}) {tag} rel diff {err:.3e} > 1e-12"
                    );
                }
            }
        }
    }

    #[test]
    fn semi_direct_eri_cache_matches_full_and_direct_and_tiny_budget_safe() {
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396000, 0.0),
            ("C", 1.208971, 0.698000, 0.0),
            ("C", 1.208971, -0.698000, 0.0),
            ("C", 0.000000, -1.396000, 0.0),
            ("C", -1.208971, -0.698000, 0.0),
            ("C", -1.208971, 0.698000, 0.0),
            ("H", 0.000000, 2.482000, 0.0),
            ("H", 2.149475, 1.241000, 0.0),
            ("H", 2.149475, -1.241000, 0.0),
            ("H", 0.000000, -2.482000, 0.0),
            ("H", -2.149475, -1.241000, 0.0),
            ("H", -2.149475, 1.241000, 0.0),
        ]);
        let basis = basis_sets::load_builtin_basis("6-31G(d)", &benzene, None).expect("basis");
        let schwarz = SchwarzMatrix::compute(&basis).expect("schwarz");
        let n = basis.n_basis();
        let p = synth_sym_density(n, 0.42);
        let (j_dir, k_dir) =
            build_jk_direct_screened(&basis, &schwarz, &p, 1.0e-12, None, true, true)
                .expect("direct");
        let full_mode =
            SemiDirectEriCache::try_build_mode(&basis, &schwarz, 1.0e-12, None, 1 << 29)
                .expect("full mode");
        let EriCacheMode::Full(full_cache) = full_mode else {
            panic!("expected Full mode for 512 MB budget");
        };
        let (j_full, k_full) = full_cache.contract_jk(&basis, &p).expect("full jk");
        assert!(max_rel_diff(&j_full, &j_dir) <= 1.0e-11);
        assert!(max_rel_diff(&k_full, &k_dir) <= 1.0e-11);

        // Partial budget (~35% of full bytes) triggers SemiDirect mode and matches within 1e-11.
        let partial_budget = (full_cache.bytes_used / 3).max(65_536);
        let sd_mode =
            SemiDirectEriCache::try_build_mode(&basis, &schwarz, 1.0e-12, None, partial_budget)
                .expect("semi direct mode");
        let EriCacheMode::SemiDirect(sd) = sd_mode else {
            panic!("expected SemiDirect mode for partial budget {partial_budget}");
        };
        assert!(sd.cached.bytes_used <= partial_budget + 4096);
        let (j_sd, k_sd) = sd
            .contract_jk(&basis, &schwarz, &p, 1.0e-12, None, true, true)
            .expect("sd jk");
        let ej = max_rel_diff(&j_sd, &j_full);
        let ek = max_rel_diff(&k_sd, &k_full);
        assert!(ej <= 1.0e-11, "semi-direct J rel diff {ej:.3e}");
        assert!(ek <= 1.0e-11, "semi-direct K rel diff {ek:.3e}");

        // Tiny budget (1 KB) falls back safely to Disabled without error or OOM.
        let tiny_mode = SemiDirectEriCache::try_build_mode(&basis, &schwarz, 1.0e-12, None, 1024)
            .expect("tiny mode");
        assert!(
            !matches!(tiny_mode, EriCacheMode::Full(_)),
            "tiny budget must not build Full cache"
        );
    }
}
