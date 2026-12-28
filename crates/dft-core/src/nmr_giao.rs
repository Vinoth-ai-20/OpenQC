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
use crate::ks::{DftResult, eval_active_ao_and_grad, precompute_sph_mats};
use crate::xc::{XcFunctional, evaluate_xc_point};

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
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
    let all_shells: Vec<usize> = (0..basis.shells.len()).collect();

    let mut ao_centers = vec![[0.0_f64; 3]; n];
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        let nf = shell.n_functions();
        for c in &mut ao_centers[off..off + nf] {
            *c = shell.center_bohr.0;
        }
    }

    let accum = grid
        .points
        .par_iter()
        .fold(
            || vec![0.0_f64; 3 * n2],
            |mut acc, pt| {
                let w = pt.weight;
                if w <= 1.0e-18 {
                    return acc;
                }
                let r = pt.coords_bohr;
                let r_o = [
                    r[0] - gauge_origin_bohr[0],
                    r[1] - gauge_origin_bohr[1],
                    r[2] - gauge_origin_bohr[2],
                ];
                let mut phi = vec![0.0_f64; n];
                let mut gx = vec![0.0_f64; if is_gga { n } else { 0 }];
                let mut gy = vec![0.0_f64; if is_gga { n } else { 0 }];
                let mut gz = vec![0.0_f64; if is_gga { n } else { 0 }];
                eval_active_ao_and_grad(
                    r,
                    basis,
                    &sph_mats,
                    &all_shells,
                    is_gga,
                    &mut phi,
                    &mut gx,
                    &mut gy,
                    &mut gz,
                );

                // rho = sum_{mu,nu} P_{mu,nu} phi_mu phi_nu
                let mut p_phi = vec![0.0_f64; n];
                for mu in 0..n {
                    let row = &density_row_major[mu * n..(mu + 1) * n];
                    let mut s = 0.0_f64;
                    for nu in 0..n {
                        s += row[nu] * phi[nu];
                    }
                    p_phi[mu] = s;
                }
                let mut rho = 0.0_f64;
                for mu in 0..n {
                    rho += phi[mu] * p_phi[mu];
                }
                if rho <= 1.0e-18 {
                    return acc;
                }
                let ra = 0.5 * rho;
                let (gaa, grad_a) = if is_gga {
                    let mut dx = 0.0_f64;
                    let mut dy = 0.0_f64;
                    let mut dz = 0.0_f64;
                    for mu in 0..n {
                        let p = p_phi[mu];
                        dx += gx[mu] * p;
                        dy += gy[mu] * p;
                        dz += gz[mu] * p;
                    }
                    // grad(rho) = 2 sum_mu grad(phi_mu) (P phi)_mu, so grad(rho_a) = 0.5 * grad(rho)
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

                let half_w = 0.5 * w;
                for mu in 0..n {
                    let pm = phi[mu];
                    if pm.abs() < 1.0e-15
                        && (!is_gga || (gx[mu].abs() + gy[mu].abs() + gz[mu].abs()) < 1.0e-15)
                    {
                        continue;
                    }
                    let rm = ao_centers[mu];
                    for nu in 0..n {
                        let rn = ao_centers[nu];
                        let dx_c = rm[0] - rn[0];
                        let dy_c = rm[1] - rn[1];
                        let dz_c = rm[2] - rn[2];
                        if dx_c * dx_c + dy_c * dy_c + dz_c * dz_c <= 1.0e-30 {
                            continue;
                        }
                        let pn = phi[nu];
                        let pp = pm * pn;
                        let rab = [dx_c, dy_c, dz_c];
                        let g_mn = if is_gga {
                            let dgrad = [
                                gx[mu] * pn + pm * gx[nu],
                                gy[mu] * pn + pm * gy[nu],
                                gz[mu] * pn + pm * gz[nu],
                            ];
                            v_rho * pp + wg[0] * dgrad[0] + wg[1] * dgrad[1] + wg[2] * dgrad[2]
                        } else {
                            v_rho * pp
                        };
                        let c1 = cross(rab, r_o);
                        if is_gga {
                            let c2 = cross(rab, wg);
                            for beta in 0..3 {
                                acc[beta * n2 + mu * n + nu] +=
                                    half_w * (c1[beta] * g_mn + c2[beta] * pp);
                            }
                        } else {
                            for beta in 0..3 {
                                acc[beta * n2 + mu * n + nu] += half_w * c1[beta] * g_mn;
                            }
                        }
                    }
                }
                acc
            },
        )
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
            for nu in 0..n {
                // Explicitly antisymmetrize to remove floating-point noise
                let v = 0.5 * (accum[base + mu * n + nu] - accum[base + nu * n + mu]);
                mat.set(mu, nu, v);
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
