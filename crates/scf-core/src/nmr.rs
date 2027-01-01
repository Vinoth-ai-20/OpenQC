//! Analytical Coupled-Perturbed Hartree-Fock (`CPHF`) magnetic NMR shielding tensors
//! (closed-shell **HF GIAO** via direct iterative PCG) and static electric-dipole polarizability tensors.
//!
//! Gauge-Including Atomic Orbital (London orbital) equations follow:
//! - Ditchfield, R. (1974), *Mol. Phys.* 27, 789–807.
//! - Wolinski, K., Hinton, J. F., & Pulay, P. (1990), *J. Am. Chem. Soc.* 112, 8251–8260.
//! - Helgaker, T., & Jørgensen, P. (1991), *J. Chem. Phys.* 95, 2595–2601.
//!
//! The default `compute_nmr_shielding` entry point uses **GIAO** with a direct iterative
//! preconditioned conjugate gradient (PCG) magnetic CPHF solver ($O(N^2)$ memory).

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::{
    InCoreEriCache, SchwarzMatrix, build_k_antisym_direct_batch, compute_eri_tensor,
    compute_giao_dia_integrals, compute_giao_fock_deriv_exchange, compute_giao_one_electron_derivs,
    compute_nmr_integrals, compute_one_electron_integrals, try_build_eri_cache,
};
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

use crate::RhfResult;

/// Fine-structure constant alpha (CODATA 2018): `alpha^2 * 1e6` ppm conversion factor.
const FINE_STRUCTURE_ALPHA: f64 = 7.297_352_569_3e-3;

/// Default residual convergence tolerance for the direct iterative PCG magnetic CPHF solver.
pub const DEFAULT_CPHF_MAG_TOL: f64 = 1.0e-8;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomShieldingTensor {
    pub atom_index: usize,
    pub symbol: String,
    pub isotropic_ppm: f64,
    pub anisotropy_ppm: f64,
    pub diamagnetic_iso_ppm: f64,
    pub paramagnetic_iso_ppm: f64,
    pub eigenvalues_ppm: [f64; 3],
    /// Row-major `3x3` shielding tensor $\sigma_{\alpha\beta}$ in ppm.
    pub tensor_ppm: [f64; 9],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NmrResult {
    pub gauge_origin_bohr: [f64; 3],
    #[serde(default)]
    pub is_giao: bool,
    pub atom_shieldings: Vec<AtomShieldingTensor>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shifts_ppm: Vec<Option<f64>>,
}

/// Idealized tetrahedral ($T_d$) tetramethylsilane (TMS, $\text{Si(CH}_3)_4$) reference geometry.
///
/// Provenance: standard experimental gas-phase bond lengths ($r_{\text{Si-C}} = 1.875\text{ Å}$,
/// $r_{\text{C-H}} = 1.094\text{ Å}$, exact tetrahedral bond angles $109.4712^\circ$, staggered
/// methyl orientation; CCCBDB / NIST standard geometry).
pub fn tms_reference_molecule() -> Result<Molecule> {
    use molecule_model::Atom;
    use quantum_types::{Charge, Element, SpinMultiplicity};

    let mut atoms = vec![Atom::from_angstrom(
        Element::from_symbol("Si")?,
        [0.0, 0.0, 0.0],
    )];
    let si_c = 1.875_f64;
    let c_h = 1.094_f64;
    let inv_s3 = 1.0 / 3.0_f64.sqrt();
    let c_dirs = [
        [inv_s3, inv_s3, inv_s3],
        [inv_s3, -inv_s3, -inv_s3],
        [-inv_s3, inv_s3, -inv_s3],
        [-inv_s3, -inv_s3, inv_s3],
    ];
    let c_el = Element::from_symbol("C")?;
    let h_el = Element::from_symbol("H")?;
    for &cd in &c_dirs {
        let cx = si_c * cd[0];
        let cy = si_c * cd[1];
        let cz = si_c * cd[2];
        atoms.push(Atom::from_angstrom(c_el, [cx, cy, cz]));
        for &od in &c_dirs {
            if (od[0] - cd[0]).abs() < 1.0e-9
                && (od[1] - cd[1]).abs() < 1.0e-9
                && (od[2] - cd[2]).abs() < 1.0e-9
            {
                continue;
            }
            atoms.push(Atom::from_angstrom(
                h_el,
                [cx + c_h * od[0], cy + c_h * od[1], cz + c_h * od[2]],
            ));
        }
    }
    Molecule::new("TMS_reference", atoms, Charge(0), SpinMultiplicity(1))
}

/// Average isotropic shielding per element symbol across a reference calculation (e.g., TMS).
#[must_use]
pub fn reference_shieldings_by_symbol(ref_nmr: &NmrResult) -> Vec<(String, f64)> {
    let mut acc: std::collections::BTreeMap<String, (f64, usize)> =
        std::collections::BTreeMap::new();
    for s in &ref_nmr.atom_shieldings {
        let e = acc.entry(s.symbol.clone()).or_insert((0.0, 0));
        e.0 += s.isotropic_ppm;
        e.1 += 1;
    }
    acc.into_iter()
        .map(|(sym, (sum, cnt))| (sym, sum / cnt as f64))
        .collect()
}

/// Apply chemical-shift referencing ($\delta = \sigma_{\text{ref}} - \sigma_{\text{iso}}$)
/// to an [`NmrResult`] in place.
pub fn apply_reference_shifts(
    nmr: &mut NmrResult,
    ref_name: &str,
    ref_by_symbol: &[(String, f64)],
) {
    nmr.reference = Some(ref_name.to_string());
    nmr.shifts_ppm = nmr
        .atom_shieldings
        .iter()
        .map(|a| {
            ref_by_symbol
                .iter()
                .find(|(sym, _)| sym.eq_ignore_ascii_case(&a.symbol))
                .map(|(_, sigma_ref)| sigma_ref - a.isotropic_ppm)
        })
        .collect();
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolarizabilityResult {
    /// Static electric dipole polarizability tensor $\alpha_{ij}$ in $a_0^3$ (row-major `3x3`).
    pub tensor_au: [f64; 9],
    pub isotropic_au: f64,
    pub anisotropy_au: f64,
}

/// Evaluate center-of-nuclear-charge molecular gauge origin in Bohr.
fn center_of_nuclear_charge(molecule: &Molecule) -> [f64; 3] {
    let mut sum_z = 0.0;
    let mut c = [0.0; 3];
    for a in &molecule.atoms {
        let z = a.nuclear_charge.abs().max(1.0e-3);
        sum_z += z;
        for q in 0..3 {
            c[q] += z * a.position_bohr.0[q];
        }
    }
    if sum_z > 0.0 {
        for v in &mut c {
            *v /= sum_z;
        }
    }
    c
}

/// Transform AO matrix `mat` (`n x n`) into `(virt x occ)` MO block (`nv x n_occ`, row-major).
fn transform_vo_block(
    mat: &Matrix64,
    mo: &[f64],
    n: usize,
    n_indep: usize,
    n_occ: usize,
) -> Vec<f64> {
    let nv = n_indep.saturating_sub(n_occ);
    let mut tmp = vec![0.0; n * n_occ];
    for mu in 0..n {
        for nu in 0..n {
            let mval = mat.get(mu, nu);
            if mval == 0.0 {
                continue;
            }
            for i in 0..n_occ {
                tmp[mu * n_occ + i] += mval * mo[nu * n_indep + i];
            }
        }
    }
    let mut out = vec![0.0; nv * n_occ];
    for a in 0..nv {
        for mu in 0..n {
            let w = mo[mu * n_indep + (n_occ + a)];
            if w == 0.0 {
                continue;
            }
            for i in 0..n_occ {
                out[a * n_occ + i] += w * tmp[mu * n_occ + i];
            }
        }
    }
    out
}

/// Build an antisymmetric AO matrix $D = 2(C_{\text{virt}} U C_{\text{occ}}^T - C_{\text{occ}} U^T C_{\text{virt}}^T)$
/// from a `virt x occ` MO matrix `u` (`nv x n_occ`, row-major).
fn build_antisym_ao_density(
    u: &[f64],
    mo: &[f64],
    n: usize,
    n_indep: usize,
    n_occ: usize,
) -> Vec<f64> {
    let nv = n_indep.saturating_sub(n_occ);
    // tmp[mu, i] = sum_a C_{mu, n_occ+a} * u[a, i]
    let mut tmp = vec![0.0_f64; n * n_occ];
    for mu in 0..n {
        for a in 0..nv {
            let c_ma = mo[mu * n_indep + (n_occ + a)];
            if c_ma == 0.0 {
                continue;
            }
            for i in 0..n_occ {
                tmp[mu * n_occ + i] += c_ma * u[a * n_occ + i];
            }
        }
    }
    let mut d = vec![0.0_f64; n * n];
    for mu in 0..n {
        for nu in 0..n {
            let mut acc = 0.0;
            for i in 0..n_occ {
                acc += tmp[mu * n_occ + i] * mo[nu * n_indep + i]
                    - mo[mu * n_indep + i] * tmp[nu * n_occ + i];
            }
            d[mu * n + nu] = 2.0 * acc;
        }
    }
    d
}

/// Direct, Schwarz-screened, `rayon`-parallelized exchange contraction for a real antisymmetric
/// AO density matrix `d_ao` ($D^T = -D$):
///
/// $$G_{\mu\nu}[D] = -\frac{1}{2}\sum_{\lambda\sigma} (\mu\lambda|\nu\sigma)\,D_{\lambda\sigma}.$$
///
/// The Coulomb term vanishes identically by antisymmetry of $D$.
/// Contract real antisymmetric density matrix(es) with exact exchange using `EriCache` when
/// available, or the `rayon`-parallelized direct fallback otherwise.
fn contract_exchange_antisym_batch(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_cache: Option<&InCoreEriCache>,
    d_aos: &[&[f64]],
    threshold: f64,
    exchange_scale: f64,
) -> Result<Vec<Matrix64>> {
    if d_aos.is_empty() || exchange_scale.abs() < 1.0e-15 {
        return Ok(vec![
            Matrix64::zeros(basis.n_basis(), basis.n_basis());
            d_aos.len()
        ]);
    }
    if let Some(cache) = eri_cache {
        cache.contract_k_antisym_batch(basis, d_aos, exchange_scale)
    } else {
        build_k_antisym_direct_batch(basis, schwarz, d_aos, threshold, exchange_scale)
    }
}

/// Apply the direct magnetic CPHF Hessian operator $A_{\text{mag}} u$ (no $O(N^4)$ storage):
///
/// $$(A_{\text{mag}} u)_{ai} = (\varepsilon_a - \varepsilon_i) u_{ai} + G_{ai}\!\left[2(C_v u C_o^T - C_o u^T C_v^T)\right].$$
#[allow(clippy::too_many_arguments)]
fn apply_a_mag_direct(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_cache: Option<&InCoreEriCache>,
    mo: &[f64],
    eps: &[f64],
    n: usize,
    n_indep: usize,
    n_occ: usize,
    u: &[f64],
    threshold: f64,
    exchange_scale: f64,
) -> Result<Vec<f64>> {
    let nv = n_indep.saturating_sub(n_occ);
    let d_ao = build_antisym_ao_density(u, mo, n, n_indep, n_occ);
    let g_ao = contract_exchange_antisym_batch(
        basis,
        schwarz,
        eri_cache,
        &[d_ao.as_slice()],
        threshold,
        exchange_scale,
    )?
    .pop()
    .ok_or_else(|| EngineError::Numerical("missing exchange contraction output".into()))?;
    let mut out = transform_vo_block(&g_ao, mo, n, n_indep, n_occ);
    for a in 0..nv {
        for i in 0..n_occ {
            let k = a * n_occ + i;
            out[k] += (eps[n_occ + a] - eps[i]) * u[k];
        }
    }
    Ok(out)
}

/// Solve the symmetric positive-definite magnetic CPHF equation $A_{\text{mag}} u = b$
/// using preconditioned conjugate gradient (PCG) with diagonal preconditioner $M_{ai}^{-1} = (\varepsilon_a - \varepsilon_i)^{-1}$.
#[allow(clippy::too_many_arguments)]
fn solve_magnetic_cphf_pcg(
    basis: &BasisSet,
    schwarz: &SchwarzMatrix,
    eri_cache: Option<&InCoreEriCache>,
    mo: &[f64],
    eps: &[f64],
    n: usize,
    n_indep: usize,
    n_occ: usize,
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
    threshold: f64,
    exchange_scale: f64,
) -> Result<(Vec<f64>, usize)> {
    let nv = n_indep.saturating_sub(n_occ);
    let n_ov = nv * n_occ;
    if n_ov == 0 {
        return Ok((Vec::new(), 0));
    }
    let rhs_norm = rhs.iter().map(|v| v * v).sum::<f64>().sqrt();
    if rhs_norm < 1.0e-15 {
        return Ok((vec![0.0_f64; n_ov], 0));
    }

    let inv_diag: Vec<f64> = (0..nv)
        .flat_map(|a| {
            (0..n_occ).map(move |i| {
                let d = eps[n_occ + a] - eps[i];
                if d.abs() > 1.0e-12 { 1.0 / d } else { 1.0 }
            })
        })
        .collect();

    // Pure DFT (c_x == 0): A_mag is strictly diagonal; exact solution in one step.
    if exchange_scale.abs() < 1.0e-15 {
        return Ok((rhs.iter().zip(&inv_diag).map(|(b, m)| b * m).collect(), 1));
    }

    // Initial guess x = M^{-1} b
    let mut x: Vec<f64> = rhs.iter().zip(&inv_diag).map(|(b, m)| b * m).collect();
    let ax = apply_a_mag_direct(
        basis,
        schwarz,
        eri_cache,
        mo,
        eps,
        n,
        n_indep,
        n_occ,
        &x,
        threshold,
        exchange_scale,
    )?;
    let mut r: Vec<f64> = rhs.iter().zip(&ax).map(|(b, a)| b - a).collect();
    let mut z: Vec<f64> = r.iter().zip(&inv_diag).map(|(rv, m)| rv * m).collect();
    let mut p_vec = z.clone();
    let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();

    for iter in 0..max_iter {
        let r_norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        if r_norm <= tol * rhs_norm.max(1.0) {
            return Ok((x, iter + 1));
        }
        let ap = apply_a_mag_direct(
            basis,
            schwarz,
            eri_cache,
            mo,
            eps,
            n,
            n_indep,
            n_occ,
            &p_vec,
            threshold,
            exchange_scale,
        )?;
        let pap: f64 = p_vec.iter().zip(&ap).map(|(a, b)| a * b).sum();
        if pap.abs() < 1.0e-30 {
            return Ok((x, iter + 1));
        }
        let alpha = rz / pap;
        for k in 0..n_ov {
            x[k] += alpha * p_vec[k];
            r[k] -= alpha * ap[k];
        }
        let r_norm_new = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        if r_norm_new <= tol * rhs_norm.max(1.0) {
            return Ok((x, iter + 1));
        }
        for k in 0..n_ov {
            z[k] = r[k] * inv_diag[k];
        }
        let rz_new: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
        let beta = if rz.abs() > 1.0e-30 { rz_new / rz } else { 0.0 };
        for k in 0..n_ov {
            p_vec[k] = z[k] + beta * p_vec[k];
        }
        rz = rz_new;
    }

    Ok((x, max_iter))
}

/// Compute closed-shell **HF GIAO** NMR chemical shielding tensors (ppm) at the specified
/// global gauge origin (origin-independent to machine precision).
pub fn compute_nmr_shielding_giao(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    gauge_origin_bohr: [f64; 3],
    cphf_tol: f64,
) -> Result<NmrResult> {
    compute_nmr_shielding_giao_with_xc(
        molecule,
        basis,
        &rhf.mo_coefficients,
        &rhf.orbital_energies_ha,
        &rhf.density_matrix,
        rhf.n_basis,
        rhf.n_independent,
        rhf.n_electrons,
        1.0,
        None,
        gauge_origin_bohr,
        cphf_tol,
    )
}

/// Generalized closed-shell **HF / RKS GIAO** NMR chemical shielding solver supporting
/// pure/hybrid DFT exact-exchange scaling (`exchange_scale = c_x`) and an optional London-phase
/// XC derivative matrix `vxc_b` ($\tilde{V}^{\text{xc}, B_\beta}$).
#[allow(clippy::too_many_arguments)]
pub fn compute_nmr_shielding_giao_with_xc(
    molecule: &Molecule,
    basis: &BasisSet,
    mo_coefficients: &[f64],
    orbital_energies_ha: &[f64],
    density_matrix: &[f64],
    n: usize,
    n_indep: usize,
    n_electrons: usize,
    exchange_scale: f64,
    vxc_b: Option<&[Matrix64; 3]>,
    gauge_origin_bohr: [f64; 3],
    cphf_tol: f64,
) -> Result<NmrResult> {
    let n_occ = n_electrons / 2;
    let nv = n_indep.saturating_sub(n_occ);
    let n_atoms = molecule.atoms.len();
    let positions: Vec<[f64; 3]> = molecule.atoms.iter().map(|a| a.position_bohr.0).collect();
    let charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    let threshold = 1.0e-12_f64;

    let profile = std::env::var_os("OPENQC_NMR_PROFILE").is_some_and(|v| v != "0");
    let t0 = std::time::Instant::now();
    let g1e = compute_giao_one_electron_derivs(basis, &positions, &charges, gauge_origin_bohr)?;
    let t_1e = t0.elapsed().as_secs_f64();

    let t1 = std::time::Instant::now();
    let g_dia = compute_giao_dia_integrals(basis, &positions, gauge_origin_bohr)?;
    let nmr_ints = compute_nmr_integrals(basis, &positions, gauge_origin_bohr)?;
    let t_dia_pso = t1.elapsed().as_secs_f64();

    let t2 = std::time::Instant::now();
    let g_2e_b = compute_giao_fock_deriv_exchange(
        basis,
        density_matrix,
        gauge_origin_bohr,
        threshold,
        exchange_scale,
    )?;
    let t_gb = t2.elapsed().as_secs_f64();

    let t3 = std::time::Instant::now();
    let schwarz = SchwarzMatrix::compute(basis)?;
    let eri_cache = if exchange_scale.abs() >= 1.0e-15 {
        let budget = std::env::var("OPENQC_NMR_ERI_CACHE_BUDGET_BYTES")
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
            .or_else(|| {
                let (host_mb, _) = compute_backend::host_ram_mb_and_physical_cores();
                let bytes = match host_mb {
                    Some(mb) if mb > 0.0 => ((mb * 1024.0 * 1024.0) * 0.5) as u64,
                    _ => 2_u64 * 1024 * 1024 * 1024,
                };
                Some(bytes.max(64 * 1024 * 1024))
            });
        try_build_eri_cache(basis, &schwarz, threshold, None, budget)?
    } else {
        None
    };
    let t_cache = t3.elapsed().as_secs_f64();

    let p_hf = Matrix64::from_row_major(n, n, density_matrix)?;
    let ppm_scale = FINE_STRUCTURE_ALPHA * FINE_STRUCTURE_ALPHA * 1.0e6;
    let eps = orbital_energies_ha;

    // P_occ^B = -0.5 * P * S^B * P (real antisymmetric) for all 3 components in one batch
    let t4 = std::time::Instant::now();
    let mut p_occ_b: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0_f64; n * n]);
    for beta in 0..3 {
        let ps = p_hf.matmul(&g1e.overlap_b[beta])?;
        let psp = ps.matmul(&p_hf)?;
        for i in 0..n {
            for j in 0..n {
                p_occ_b[beta][i * n + j] = -0.5 * psp.get(i, j);
            }
        }
    }
    let g_occ_batch = contract_exchange_antisym_batch(
        basis,
        &schwarz,
        eri_cache.as_ref(),
        &[
            p_occ_b[0].as_slice(),
            p_occ_b[1].as_slice(),
            p_occ_b[2].as_slice(),
        ],
        threshold,
        exchange_scale,
    )?;

    // Build total perturbed AO density matrices P^{B_beta} = P_occ^{B_beta} + P_ov^{B_beta}
    let mut p_b: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0_f64; n * n]);
    let mut iters = [0_usize; 3];
    for beta in 0..3 {
        // Skeleton Fock derivative in (virt x occ) MO block:
        // F_ai^B = T_ai^B + V_ai^B + G_ai^B[P] + Vxc_ai^B + G_ai[P_occ^B] - S_ai^B * eps_i
        let t_vo = transform_vo_block(&g1e.kinetic_b[beta], mo_coefficients, n, n_indep, n_occ);
        let v_vo = transform_vo_block(&g1e.nuclear_b[beta], mo_coefficients, n, n_indep, n_occ);
        let gb_vo = transform_vo_block(&g_2e_b[beta], mo_coefficients, n, n_indep, n_occ);
        let gocc_vo = transform_vo_block(&g_occ_batch[beta], mo_coefficients, n, n_indep, n_occ);
        let s_vo = transform_vo_block(&g1e.overlap_b[beta], mo_coefficients, n, n_indep, n_occ);
        let vxc_vo =
            vxc_b.map(|arr| transform_vo_block(&arr[beta], mo_coefficients, n, n_indep, n_occ));

        let n_ov = nv * n_occ;
        let mut rhs = vec![0.0_f64; n_ov];
        for a in 0..nv {
            for (i, &eps_i) in eps.iter().enumerate().take(n_occ) {
                let k = a * n_occ + i;
                let vxc_k = vxc_vo.as_ref().map_or(0.0, |v| v[k]);
                rhs[k] = -(t_vo[k] + v_vo[k] + gb_vo[k] + vxc_k + gocc_vo[k] - s_vo[k] * eps_i);
            }
        }

        let (u_b, n_it) = solve_magnetic_cphf_pcg(
            basis,
            &schwarz,
            eri_cache.as_ref(),
            mo_coefficients,
            eps,
            n,
            n_indep,
            n_occ,
            &rhs,
            cphf_tol,
            100,
            threshold,
            exchange_scale,
        )?;
        iters[beta] = n_it;
        let p_ov_b = build_antisym_ao_density(&u_b, mo_coefficients, n, n_indep, n_occ);
        for k in 0..(n * n) {
            p_b[beta][k] = p_occ_b[beta][k] + p_ov_b[k];
        }
    }
    let t_cphf = t4.elapsed().as_secs_f64();
    let t5 = std::time::Instant::now();

    let mut atom_shieldings = Vec::with_capacity(n_atoms);
    for a_idx in 0..n_atoms {
        let mut s_dia = [0.0_f64; 9];
        for comp in 0..9 {
            let tr = p_hf.frobenius_dot(&g_dia[a_idx][comp])?;
            s_dia[comp] = ppm_scale * tr;
        }
        let dia_iso = (s_dia[0] + s_dia[4] + s_dia[8]) / 3.0;

        let mut s_para = [0.0_f64; 9];
        for alpha in 0..3 {
            let pso = &nmr_ints.pso_per_atom[a_idx][alpha];
            for beta in 0..3 {
                let mut tr = 0.0;
                for mu in 0..n {
                    for nu in 0..n {
                        tr += p_b[beta][mu * n + nu] * pso.get(mu, nu);
                    }
                }
                s_para[alpha * 3 + beta] = -ppm_scale * tr;
            }
        }
        let para_iso = (s_para[0] + s_para[4] + s_para[8]) / 3.0;

        let mut tensor = [0.0_f64; 9];
        for k in 0..9 {
            tensor[k] = s_dia[k] + s_para[k];
        }
        let mut sym = Matrix64::zeros(3, 3);
        for r in 0..3 {
            for c in 0..3 {
                sym.set(r, c, 0.5 * (tensor[r * 3 + c] + tensor[c * 3 + r]));
            }
        }
        let eig = sym.symmetric_eigh()?;
        let ev = [eig.eigenvalues[0], eig.eigenvalues[1], eig.eigenvalues[2]];
        let iso = (ev[0] + ev[1] + ev[2]) / 3.0;
        let aniso = ev[2] - 0.5 * (ev[0] + ev[1]);

        atom_shieldings.push(AtomShieldingTensor {
            atom_index: a_idx,
            symbol: molecule.atoms[a_idx].element.symbol.to_string(),
            isotropic_ppm: iso,
            anisotropy_ppm: aniso,
            diamagnetic_iso_ppm: dia_iso,
            paramagnetic_iso_ppm: para_iso,
            eigenvalues_ppm: ev,
            tensor_ppm: tensor,
        });
    }

    let t_asm = t5.elapsed().as_secs_f64();
    if profile {
        let cached = eri_cache.is_some();
        eprintln!(
            "NMR profile (n={n}, cache={cached}, iters={iters:?}): 1e={t_1e:.3}s dia_pso={t_dia_pso:.3}s gb={t_gb:.3}s cache_build={t_cache:.3}s cphf={t_cphf:.3}s asm={t_asm:.3}s total={:.3}s",
            t_1e + t_dia_pso + t_gb + t_cache + t_cphf + t_asm
        );
    }

    Ok(NmrResult {
        gauge_origin_bohr,
        is_giao: true,
        atom_shieldings,
        reference: None,
        shifts_ppm: Vec::new(),
    })
}

/// Default closed-shell NMR shielding entry point: runs **HF GIAO** centered at the molecular
/// center of nuclear charge with direct iterative PCG CPHF (`tol = 1e-8`).
pub fn compute_nmr_shielding(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<NmrResult> {
    let gauge_origin = center_of_nuclear_charge(molecule);
    compute_nmr_shielding_giao(molecule, basis, rhf, gauge_origin, DEFAULT_CPHF_MAG_TOL)
}

fn transform_ao_eri_all_mo(ao_eri: &[f64], n: usize, c: &[f64], m: usize) -> Vec<f64> {
    // O(N^5) 4-quarter MO transformation (c is row-major n x m)
    let mut t1 = vec![0.0; n * n * n * m];
    for pqr in 0..(n * n * n) {
        let sb = pqr * n;
        let db = pqr * m;
        for s in 0..n {
            let v = ao_eri[sb + s];
            if v == 0.0 {
                continue;
            }
            for i4 in 0..m {
                t1[db + i4] += v * c[s * m + i4];
            }
        }
    }
    let mut t2 = vec![0.0; n * n * m * m];
    for pq in 0..(n * n) {
        let sb = pq * n * m;
        let db = pq * m * m;
        for r in 0..n {
            for i3 in 0..m {
                let w = c[r * m + i3];
                if w == 0.0 {
                    continue;
                }
                for i4 in 0..m {
                    t2[db + i3 * m + i4] += w * t1[sb + r * m + i4];
                }
            }
        }
    }
    drop(t1);
    let m2 = m * m;
    let mut t3 = vec![0.0; n * m * m2];
    for p in 0..n {
        let sb = p * n * m2;
        let db = p * m * m2;
        for q in 0..n {
            for i2 in 0..m {
                let w = c[q * m + i2];
                if w == 0.0 {
                    continue;
                }
                let src = &t2[sb + q * m2..sb + (q + 1) * m2];
                let dst = &mut t3[db + i2 * m2..db + (i2 + 1) * m2];
                for rs in 0..m2 {
                    dst[rs] += w * src[rs];
                }
            }
        }
    }
    drop(t2);
    let m3 = m * m2;
    let mut out = vec![0.0; m * m3];
    for p in 0..n {
        let src = &t3[p * m3..(p + 1) * m3];
        for i1 in 0..m {
            let w = c[p * m + i1];
            if w == 0.0 {
                continue;
            }
            let dst = &mut out[i1 * m3..(i1 + 1) * m3];
            for k in 0..m3 {
                dst[k] += w * src[k];
            }
        }
    }
    out
}

/// Compute analytical CPHF static electric dipole polarizability tensor $\alpha_{ij}$ in $a_0^3$.
pub fn compute_static_polarizability(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<PolarizabilityResult> {
    let n = rhf.n_basis;
    let n_indep = rhf.n_independent;
    let n_occ = rhf.n_electrons / 2;
    let nv = n_indep.saturating_sub(n_occ);
    let n_ov = n_occ * nv;

    if n_ov == 0 {
        return Ok(PolarizabilityResult {
            tensor_au: [0.0; 9],
            isotropic_au: 0.0,
            anisotropy_au: 0.0,
        });
    }

    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ao_eri = compute_eri_tensor(basis)?;
    let mo_eri = transform_ao_eri_all_mo(&ao_eri, n, &rhf.mo_coefficients, n_indep);
    let idx4 = |p: usize, q: usize, r: usize, s: usize| -> usize {
        ((p * n_indep + q) * n_indep + r) * n_indep + s
    };
    let eps = &rhf.orbital_energies_ha;

    let mut a_elec = Matrix64::zeros(n_ov, n_ov);
    for a in 0..nv {
        for i in 0..n_occ {
            let r = a * n_occ + i;
            for b in 0..nv {
                for j in 0..n_occ {
                    let c = b * n_occ + j;
                    let diag = if a == b && i == j {
                        eps[n_occ + a] - eps[i]
                    } else {
                        0.0
                    };
                    let val = 4.0 * mo_eri[idx4(n_occ + a, i, n_occ + b, j)]
                        - mo_eri[idx4(n_occ + a, n_occ + b, i, j)]
                        - mo_eri[idx4(n_occ + a, j, i, n_occ + b)];
                    a_elec.set(r, c, diag + val);
                }
            }
        }
    }

    let d_mats = [&one_e.dipole_x, &one_e.dipole_y, &one_e.dipole_z];
    let d_vo: [Vec<f64>; 3] = std::array::from_fn(|axis| {
        transform_vo_block(d_mats[axis], &rhf.mo_coefficients, n, n_indep, n_occ)
    });

    let mut rhs = Matrix64::zeros(n_ov, 3);
    for (axis, d_col) in d_vo.iter().enumerate() {
        for (k, &dv) in d_col.iter().enumerate().take(n_ov) {
            rhs.set(k, axis, dv);
        }
    }
    let u_sol = a_elec.solve_linear(&rhs).map_err(|e| {
        EngineError::LinearAlgebra(format!("Electric CPHF polarizability solve failed: {e}"))
    })?;

    let mut tensor = [0.0_f64; 9];
    for (i, d_row) in d_vo.iter().enumerate() {
        for j in 0..3 {
            let mut acc = 0.0;
            for (k, &dv) in d_row.iter().enumerate().take(n_ov) {
                acc += dv * u_sol.get(k, j);
            }
            tensor[i * 3 + j] = 4.0 * acc;
        }
    }

    let iso = (tensor[0] + tensor[4] + tensor[8]) / 3.0;
    let d_xx_yy = tensor[0] - tensor[4];
    let d_yy_zz = tensor[4] - tensor[8];
    let d_zz_xx = tensor[8] - tensor[0];
    let a_xy = 0.5 * (tensor[1] + tensor[3]);
    let a_xz = 0.5 * (tensor[2] + tensor[6]);
    let a_yz = 0.5 * (tensor[5] + tensor[7]);
    let aniso = (0.5
        * (d_xx_yy * d_xx_yy
            + d_yy_zz * d_yy_zz
            + d_zz_xx * d_zz_xx
            + 6.0 * (a_xy * a_xy + a_xz * a_xz + a_yz * a_yz)))
        .sqrt();

    Ok(PolarizabilityResult {
        tensor_au: tensor,
        isotropic_au: iso,
        anisotropy_au: aniso,
    })
}
