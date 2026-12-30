//! Closed-shell **RKS GIAO** NMR chemical shielding (LDA, GGA, and global hybrids).
//!
//! For a standard closed-shell singlet functional without explicit current-density dependence
//! (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0`), the electron density $\rho$ and its gradient
//! $\nabla\rho$ are even in the uniform external magnetic field $\mathbf{B}$, so
//! $\rho^{B_\beta} \equiv 0$ and $\nabla\rho^{B_\beta} \equiv 0$.
//!
//! The exchange-correlation kernel $f_{\text{xc}}$ therefore does not enter the magnetic CPKS
//! response matrix; only exact HF exchange is scaled by `c_x = functional.hf_exchange_fraction()`,
//! and the London-orbital phase factor contributes the real antisymmetric matrix
//! $\tilde{V}^{\text{xc}, B_\beta}$:
//!
//! $$\tilde{V}_{\mu\nu}^{\text{xc}, B_\beta} = \frac{1}{2}\int w(\mathbf{r})\Big\{ [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times(\mathbf{r}-\mathbf{O})]_\beta \big[v_\rho \phi_\mu\phi_\nu + \mathbf{w}_\gamma\cdot\nabla(\phi_\mu\phi_\nu)\big] + [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{w}_\gamma]_\beta\,\phi_\mu\phi_\nu \Big\}\,d\mathbf{r}.$$
//!
//! Meta-GGAs (`TPSS`, `M06-2X`) and range-separated hybrids (`wB97X-D`) are explicitly rejected
//! with [`EngineError::UnsupportedFeature`].

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use rayon::prelude::*;
use scf_core::{NmrResult, compute_nmr_shielding_giao_with_xc};

use crate::grid::{GridLevel, MolecularGrid};
use crate::ks::{DftResult, eval_active_ao_and_grad, precompute_sph_mats, shell_cutoff_radii};
use crate::xc::{XcFunctional, evaluate_xc_point};

const GIAO_XC_BATCH_SIZE: usize = 128;

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

struct VxcGiaoScratch {
    phi: Vec<f64>,
    gx: Vec<f64>,
    gy: Vec<f64>,
    gz: Vec<f64>,
    p_phi: Vec<f64>,
    active_shells: Vec<usize>,
    active_aos: Vec<usize>,
    acc: Vec<f64>,
}

impl VxcGiaoScratch {
    fn new(n: usize, is_gga: bool) -> Self {
        let ng = if is_gga { n } else { 0 };
        Self {
            phi: vec![0.0_f64; n],
            gx: vec![0.0_f64; ng],
            gy: vec![0.0_f64; ng],
            gz: vec![0.0_f64; ng],
            p_phi: vec![0.0_f64; n],
            active_shells: Vec::with_capacity(64),
            active_aos: Vec::with_capacity(n),
            acc: vec![0.0_f64; 3 * n * n],
        }
    }
}

/// Evaluate the real antisymmetric London-phase XC derivative matrices
/// $\tilde{V}^{\text{xc}, B_\beta}$ ($\beta = x, y, z$) for a closed-shell LDA/GGA/hybrid density.
pub fn compute_vxc_giao_b(
    basis: &BasisSet,
    grid: &MolecularGrid,
    functional: XcFunctional,
    density_row_major: &[f64],
    gauge_origin_bohr: [f64; 3],
) -> Result<[Matrix64; 3]> {
    if functional.is_meta_gga() || functional.rsh_params().is_some() {
        return Err(EngineError::UnsupportedFeature(format!(
            "DFT GIAO NMR is not yet supported for {} (meta-GGA / range-separated hybrid)",
            functional.name()
        )));
    }
    let n = basis.n_basis();
    let n2 = n * n;
    let is_gga = functional.is_gga();
    let sph_mats = precompute_sph_mats(basis);
    let shell_radii = shell_cutoff_radii(basis, 1.0e-12, is_gga, false);
    let shell_info: Vec<([f64; 3], f64, usize, usize)> = basis
        .shells
        .iter()
        .enumerate()
        .map(|(s_idx, sh)| {
            let r = shell_radii[s_idx];
            let r2 = if r.is_finite() { r * r } else { f64::INFINITY };
            (
                sh.center_bohr.0,
                r2,
                basis.shell_ao_offsets[s_idx],
                sh.n_functions(),
            )
        })
        .collect();

    let mut ao_centers = vec![[0.0_f64; 3]; n];
    for &(center, _, off, nf) in &shell_info {
        for c in &mut ao_centers[off..off + nf] {
            *c = center;
        }
    }

    let accum = grid
        .points
        .par_chunks(GIAO_XC_BATCH_SIZE)
        .fold(
            || VxcGiaoScratch::new(n, is_gga),
            |mut sc, batch| {
                for pt in batch {
                    let w = pt.weight;
                    if w <= 1.0e-18 {
                        continue;
                    }
                    let r = pt.coords_bohr;
                    sc.active_shells.clear();
                    sc.active_aos.clear();
                    for (s_idx, &(center, r2, off, nf)) in shell_info.iter().enumerate() {
                        let dx = r[0] - center[0];
                        let dy = r[1] - center[1];
                        let dz = r[2] - center[2];
                        if dx * dx + dy * dy + dz * dz <= r2 {
                            sc.active_shells.push(s_idx);
                            sc.active_aos.extend(off..off + nf);
                        }
                    }
                    if sc.active_aos.is_empty() {
                        continue;
                    }

                    eval_active_ao_and_grad(
                        r,
                        basis,
                        &sph_mats,
                        &sc.active_shells,
                        is_gga,
                        &mut sc.phi,
                        &mut sc.gx,
                        &mut sc.gy,
                        &mut sc.gz,
                    );

                    let n_act = sc.active_aos.len();
                    let mut rho = 0.0_f64;
                    for ia in 0..n_act {
                        let mu = sc.active_aos[ia];
                        let row = &density_row_major[mu * n..(mu + 1) * n];
                        let mut s = 0.0_f64;
                        for ib in 0..n_act {
                            s += row[sc.active_aos[ib]] * sc.phi[ib];
                        }
                        sc.p_phi[ia] = s;
                        rho += sc.phi[ia] * s;
                    }

                    if rho > 1.0e-18 {
                        let ra = 0.5 * rho;
                        let (gaa, grad_a) = if is_gga {
                            let mut dx = 0.0_f64;
                            let mut dy = 0.0_f64;
                            let mut dz = 0.0_f64;
                            for ia in 0..n_act {
                                let p = sc.p_phi[ia];
                                dx += sc.gx[ia] * p;
                                dy += sc.gy[ia] * p;
                                dz += sc.gz[ia] * p;
                            }
                            let gra = [dx, dy, dz];
                            let g = gra[0] * gra[0] + gra[1] * gra[1] + gra[2] * gra[2];
                            (g, gra)
                        } else {
                            (0.0, [0.0; 3])
                        };

                        let xc = evaluate_xc_point(functional, ra, ra, gaa, gaa, gaa);
                        let v_rho = xc.v_rho_alpha;
                        let wg = if is_gga {
                            let c = 2.0 * xc.v_gamma_aa + xc.v_gamma_ab;
                            [c * grad_a[0], c * grad_a[1], c * grad_a[2]]
                        } else {
                            [0.0; 3]
                        };

                        let r_o = [
                            r[0] - gauge_origin_bohr[0],
                            r[1] - gauge_origin_bohr[1],
                            r[2] - gauge_origin_bohr[2],
                        ];
                        let half_w = 0.5 * w;
                        for ia in 0..n_act {
                            let mu = sc.active_aos[ia];
                            let pm = sc.phi[ia];
                            let (gxm, gym, gzm) = if is_gga {
                                (sc.gx[ia], sc.gy[ia], sc.gz[ia])
                            } else {
                                (0.0, 0.0, 0.0)
                            };
                            if pm.abs() < 1.0e-15
                                && (!is_gga || (gxm.abs() + gym.abs() + gzm.abs()) < 1.0e-15)
                            {
                                continue;
                            }
                            let rm = ao_centers[mu];
                            for ib in (ia + 1)..n_act {
                                let nu = sc.active_aos[ib];
                                let rn = ao_centers[nu];
                                let dx_c = rm[0] - rn[0];
                                let dy_c = rm[1] - rn[1];
                                let dz_c = rm[2] - rn[2];
                                if dx_c * dx_c + dy_c * dy_c + dz_c * dz_c <= 1.0e-30 {
                                    continue;
                                }
                                let pn = sc.phi[ib];
                                let pp = pm * pn;
                                let rab = [dx_c, dy_c, dz_c];
                                let c1 = cross(rab, r_o);
                                let off_mn = mu * n + nu;
                                if is_gga {
                                    let g_mn = v_rho * pp
                                        + wg[0] * (gxm * pn + pm * sc.gx[ib])
                                        + wg[1] * (gym * pn + pm * sc.gy[ib])
                                        + wg[2] * (gzm * pn + pm * sc.gz[ib]);
                                    let c2 = cross(rab, wg);
                                    sc.acc[off_mn] += half_w * (c1[0] * g_mn + c2[0] * pp);
                                    sc.acc[n2 + off_mn] += half_w * (c1[1] * g_mn + c2[1] * pp);
                                    sc.acc[2 * n2 + off_mn] += half_w * (c1[2] * g_mn + c2[2] * pp);
                                } else {
                                    let g_mn = v_rho * pp;
                                    sc.acc[off_mn] += half_w * c1[0] * g_mn;
                                    sc.acc[n2 + off_mn] += half_w * c1[1] * g_mn;
                                    sc.acc[2 * n2 + off_mn] += half_w * c1[2] * g_mn;
                                }
                            }
                        }
                    }
                }
                sc
            },
        )
        .map(|sc| sc.acc)
        .reduce(
            || vec![0.0_f64; 3 * n2],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    *x += *y;
                }
                a
            },
        );

    let mut out = std::array::from_fn(|_| Matrix64::zeros(n, n));
    for (beta, mat) in out.iter_mut().enumerate() {
        let base = beta * n2;
        for mu in 0..n {
            for nu in (mu + 1)..n {
                // Exact antisymmetrization from the upper/lower accumulators
                let v = accum[base + mu * n + nu] - accum[base + nu * n + mu];
                mat.set(mu, nu, v);
                mat.set(nu, mu, -v);
            }
        }
    }
    Ok(out)
}

/// Compute closed-shell **RKS GIAO** NMR chemical shielding tensors (ppm) for LDA, GGA, and
/// global hybrid functionals (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0`).
pub fn compute_rks_nmr_shielding_giao(
    molecule: &Molecule,
    basis: &BasisSet,
    rks: &DftResult,
    grid_level: GridLevel,
    gauge_origin_bohr: [f64; 3],
    cphf_tol: f64,
) -> Result<NmrResult> {
    let functional = rks.functional;
    if functional.is_meta_gga() || functional.rsh_params().is_some() {
        return Err(EngineError::UnsupportedFeature(format!(
            "DFT GIAO NMR is not yet supported for {} (meta-GGA / range-separated hybrid)",
            functional.name()
        )));
    }
    // For closed-shell RKS in dft-core, `alpha_density_matrix` stores the total density `2 C_occ C_occ^T`.
    let total_density = &rks.alpha_density_matrix;
    let grid = MolecularGrid::build(molecule, grid_level);
    let vxc_b = compute_vxc_giao_b(basis, &grid, functional, total_density, gauge_origin_bohr)?;
    let cx = functional.hf_exchange_fraction();
    compute_nmr_shielding_giao_with_xc(
        molecule,
        basis,
        &rks.alpha_mo_coefficients,
        &rks.alpha_orbital_energies_ha,
        total_density,
        rks.n_basis,
        rks.n_independent,
        rks.n_electrons,
        cx,
        Some(&vxc_b),
        gauge_origin_bohr,
        cphf_tol,
    )
}
