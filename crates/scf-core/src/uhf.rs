//! Unrestricted Hartree-Fock (UHF) self-consistent field solver.

use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::BasisSet;
use compute_backend::ComputeBackend;
use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
use molecular_integrals::{
    OneElectronIntegrals, SchwarzMatrix, build_jk_direct, compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::AU_TO_DEBYE;
use quantum_types::{EngineError, ExternalPotential, Result, SpinKind};
use serde::{Deserialize, Serialize};

use crate::diis::DiisExtrapolator;
use crate::sad::build_sad_density;
use crate::{
    InitialGuess, ScfCycleRecord, add_matrices, matrix_to_row_major, rms_difference, sub_matrices,
};

fn default_true() -> bool {
    true
}

/// Configuration for an Unrestricted Hartree-Fock calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UhfConfig {
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub density_rms_tol: f64,
    #[serde(default = "default_true")]
    pub require_density_rms: bool,
    #[serde(default)]
    pub commutator_tol: Option<f64>,
    pub eri_threshold: f64,
    pub overlap_threshold: f64,
    pub diis_subspace: usize,
    pub guess: InitialGuess,
    /// Break alpha/beta spatial symmetry by mixing HOMO and LUMO on the initial guess (`Guess=Mix`).
    pub mix_homo_lumo: bool,
    /// Automatically engage temporary level-shifting + damping when SCF oscillates.
    #[serde(default = "default_true")]
    pub adaptive_stabilization: bool,
    /// Optional memory budget in bytes for the in-core ERI cache (`None` forces direct J/K).
    #[serde(default)]
    pub eri_cache_budget_bytes: Option<u64>,
    /// Optional occupied orbitals from a previous geometry for overlap-projected initial guess.
    #[serde(skip)]
    pub reuse_guess: Option<crate::OrbitalReuseGuess>,
}

impl Default for UhfConfig {
    fn default() -> Self {
        Self {
            max_cycles: 128,
            energy_tol: 1.0e-8,
            density_rms_tol: 1.0e-8,
            require_density_rms: true,
            commutator_tol: None,
            eri_threshold: 1.0e-12,
            overlap_threshold: DEFAULT_OVERLAP_THRESHOLD,
            diis_subspace: 8,
            guess: InitialGuess::Sad,
            mix_homo_lumo: false,
            adaptive_stabilization: true,
            eri_cache_budget_bytes: None,
            reuse_guess: None,
        }
    }
}

/// Complete converged UHF result with separate $\alpha/\beta$ orbitals, densities, and spin diagnostics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UhfResult {
    pub spin_kind: SpinKind,
    pub n_electrons: usize,
    pub n_alpha: usize,
    pub n_beta: usize,
    pub n_basis: usize,
    pub n_independent: usize,
    pub nuclear_repulsion_ha: f64,
    pub electronic_energy_ha: f64,
    pub total_energy_ha: f64,
    pub kinetic_energy_ha: f64,
    pub s_squared_exact: f64,
    pub s_squared_expectation: f64,
    pub converged: bool,
    pub cycles: Vec<ScfCycleRecord>,
    pub alpha_orbital_energies_ha: Vec<f64>,
    pub beta_orbital_energies_ha: Vec<f64>,
    pub alpha_mo_coefficients: Vec<f64>,
    pub beta_mo_coefficients: Vec<f64>,
    pub alpha_density_matrix: Vec<f64>,
    pub beta_density_matrix: Vec<f64>,
    pub mulliken_charges: Vec<f64>,
    pub mulliken_spin_densities: Vec<f64>,
    pub dipole_au: [f64; 3],
    pub dipole_debye: f64,
}

/// Execute Unrestricted Hartree-Fock SCF.
pub fn run_uhf<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &UhfConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<UhfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_uhf_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute Unrestricted Hartree-Fock SCF with an optional external density-dependent potential (e.g., PCM).
pub fn run_uhf_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &UhfConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<UhfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    let n_elec = n_alpha + n_beta;
    let n_basis = basis.n_basis();
    if n_alpha > n_basis {
        return Err(EngineError::InvalidBasisSet {
            basis: basis.name.clone(),
            reason: format!(
                "basis has {n_basis} functions but requires >= {n_alpha} alpha orbitals"
            ),
        });
    }

    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ortho = one_e
        .overlap
        .build_orthogonalizer(config.overlap_threshold)?;
    let n_indep = ortho.n_independent;
    let schwarz = SchwarzMatrix::compute(basis)?;
    let e_nn = molecule.nuclear_repulsion_energy();

    let eri_cache = molecular_integrals::try_build_eri_cache(
        basis,
        &schwarz,
        config.eri_threshold,
        None,
        config.eri_cache_budget_bytes,
    )?;

    let try_reuse =
        config.reuse_guess.is_some() && crate::guess_reuse_enabled() && !config.mix_homo_lumo;
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    let mut p_alpha = Matrix64::zeros(n_basis, n_basis);
    let mut p_beta = Matrix64::zeros(n_basis, n_basis);
    let mut eps_alpha = vec![0.0; n_indep];
    let mut eps_beta = vec![0.0; n_indep];
    let mut c_alpha = Matrix64::zeros(n_basis, n_indep);
    let mut c_beta = Matrix64::zeros(n_basis, n_indep);
    let mut cycles = Vec::with_capacity(config.max_cycles.min(32));
    let mut converged = false;
    let mut final_elec_energy = 0.0;

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                let pa_opt =
                    crate::project_occupied_orbitals(&reuse.c_occ_alpha, &one_e.overlap, backend)?;
                let pb_opt = match &reuse.c_occ_beta {
                    Some(cb) => crate::project_occupied_orbitals(cb, &one_e.overlap, backend)?,
                    None if n_beta == 0 => Some(Matrix64::zeros(n_basis, 0)),
                    None => None,
                };
                match (pa_opt, pb_opt) {
                    (Some(ca_p), Some(cb_p)) => {
                        let pa_g = build_spin_density(&ca_p, ca_p.ncols(), backend)?;
                        let pb_g = build_spin_density(&cb_p, cb_p.ncols(), backend)?;
                        Some((pa_g, pb_g))
                    }
                    _ => None,
                }
            } else {
                None
            }
        } else {
            None
        };
        if use_reuse && projected.is_none() {
            continue;
        }
        (p_alpha, p_beta) = match projected {
            Some(pair) => pair,
            None => build_initial_uhf_densities(
                molecule, basis, &one_e, &ortho.x, n_alpha, n_beta, config, backend,
            )?,
        };
        eps_alpha.fill(0.0);
        eps_beta.fill(0.0);
        c_alpha = Matrix64::zeros(n_basis, n_indep);
        c_beta = Matrix64::zeros(n_basis, n_indep);

        // Joint DIIS over stacked [F_alpha; F_beta] and [e_alpha; e_beta] preserves consistent spin-pair extrapolation
        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        let mut prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_elec_energy = 0.0;
        let mut diverged = false;
        let max_attempt_cycles = if use_reuse && config.max_cycles > 32 {
            32
        } else {
            config.max_cycles
        };

        for cycle in 1..=max_attempt_cycles {
            if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
                return Err(EngineError::Numerical(
                    "calculation cancelled by caller".into(),
                ));
            }

            let (j_a, k_a) = if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &p_alpha)?
            } else {
                build_jk_direct(basis, &schwarz, &p_alpha, config.eri_threshold)?
            };
            let (j_b, k_b) = if let Some(ref cache) = eri_cache {
                cache.contract_jk(basis, &p_beta)?
            } else {
                build_jk_direct(basis, &schwarz, &p_beta, config.eri_threshold)?
            };

            let j_tot = add_matrices(&j_a, &j_b);
            let f_alpha_vac = build_uhf_fock(&one_e.core_hamiltonian, &j_tot, &k_a);
            let f_beta_vac = build_uhf_fock(&one_e.core_hamiltonian, &j_tot, &k_b);

            // E_elec = 0.5 * [ Tr(P_a (H + F_a_vac)) + Tr(P_b (H + F_b_vac)) ] + E_ext
            let mut elec_energy = 0.5
                * (p_alpha.frobenius_dot(&add_matrices(&one_e.core_hamiltonian, &f_alpha_vac))?
                    + p_beta.frobenius_dot(&add_matrices(&one_e.core_hamiltonian, &f_beta_vac))?);
            let (f_alpha, f_beta) = if let Some(ext) = ext_pot {
                let p_tot = add_matrices(&p_alpha, &p_beta);
                let (e_ext, v_ext) = ext.evaluate(&matrix_to_row_major(&p_tot), n_basis)?;
                elec_energy += e_ext;
                let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
                (
                    add_matrices(&f_alpha_vac, &v_mat),
                    add_matrices(&f_beta_vac, &v_mat),
                )
            } else {
                (f_alpha_vac, f_beta_vac)
            };
            let total_energy = elec_energy + e_nn;
            let delta_e = if cycle == 1 {
                elec_energy
            } else {
                total_energy - prev_energy
            };

            let err_a = diis_commutator(&f_alpha, &p_alpha, &one_e.overlap, &ortho.x, backend)?;
            let err_b = diis_commutator(&f_beta, &p_beta, &one_e.overlap, &ortho.x, backend)?;
            let f_stack = stack_vertical(&f_alpha, &f_beta);
            let err_stack = stack_vertical(&err_a, &err_b);

            let (maybe_f_stack, max_diis_err) = diis.push_and_extrapolate(f_stack, err_stack);
            let (f_a_step, f_b_step) = match maybe_f_stack {
                Some(ref stacked) => split_vertical(stacked, n_basis),
                None => (f_alpha, f_beta),
            };

            let active_shift = if config.adaptive_stabilization
                && cycle > 6
                && (delta_e > 1.0e-3 || (cycle > 10 && max_diis_err > 0.1))
            {
                0.25
            } else {
                0.0
            };
            let (ea, ca) = if active_shift > 0.0 {
                crate::solve_roothaan_level_shifted(
                    &f_a_step,
                    &c_alpha,
                    n_alpha,
                    active_shift,
                    backend,
                )?
            } else {
                solve_fock(&f_a_step, &ortho.x, backend)?
            };
            let (eb, cb) = if active_shift > 0.0 {
                crate::solve_roothaan_level_shifted(
                    &f_b_step,
                    &c_beta,
                    n_beta,
                    active_shift,
                    backend,
                )?
            } else {
                solve_fock(&f_b_step, &ortho.x, backend)?
            };
            let mut new_pa = build_spin_density(&ca, n_alpha, backend)?;
            let mut new_pb = build_spin_density(&cb, n_beta, backend)?;
            if active_shift > 0.0 && cycle > 1 {
                new_pa = crate::blend_matrices(&p_alpha, &new_pa, 0.35);
                new_pb = crate::blend_matrices(&p_beta, &new_pb, 0.35);
            }

            let rms_dp =
                0.5 * (rms_difference(&new_pa, &p_alpha) + rms_difference(&new_pb, &p_beta));
            let rec = ScfCycleRecord {
                cycle,
                electronic_energy_ha: elec_energy,
                total_energy_ha: total_energy,
                delta_energy_ha: delta_e,
                rms_density_change: rms_dp,
                max_diis_error: max_diis_err,
            };
            on_cycle(&rec);
            cycles.push(rec);

            eps_alpha = ea;
            eps_beta = eb;
            c_alpha = ca;
            c_beta = cb;
            p_alpha = new_pa;
            p_beta = new_pb;
            prev_energy = total_energy;
            final_elec_energy = elec_energy;

            let e_ok = delta_e.abs() < config.energy_tol;
            let d_ok = !config.require_density_rms || rms_dp < config.density_rms_tol;
            let c_ok = config.commutator_tol.is_none_or(|tol| max_diis_err < tol);
            if cycle > 1 && e_ok && d_ok && c_ok {
                converged = true;
                break;
            }
            if use_reuse
                && (!total_energy.is_finite() || ((2..=4).contains(&cycle) && delta_e > 0.25))
            {
                diverged = true;
                break;
            }
        }

        if use_reuse && (diverged || !converged) {
            continue;
        }
        break;
    }

    if !converged {
        return Err(EngineError::Numerical(format!(
            "UHF SCF failed to converge within {} cycles (last dE={:.3e}, rms_dP={:.3e})",
            config.max_cycles,
            cycles.last().map_or(f64::NAN, |c| c.delta_energy_ha),
            cycles.last().map_or(f64::NAN, |c| c.rms_density_change),
        )));
    }

    let p_total = add_matrices(&p_alpha, &p_beta);
    let kinetic_energy_ha = p_total.frobenius_dot(&one_e.kinetic)?;

    // <S^2> = S_z(S_z + 1) + N_beta - Tr(P_alpha S P_beta S)
    let sz = 0.5 * ((n_alpha as f64) - (n_beta as f64));
    let s_squared_exact = sz * (sz + 1.0);
    let pas = backend.matmul(&p_alpha, &one_e.overlap)?;
    let pbs = backend.matmul(&p_beta, &one_e.overlap)?;
    let spin_contam = (n_beta as f64) - pas.frobenius_dot(&pbs.transpose())?;
    let s_squared_expectation = s_squared_exact + spin_contam;

    let (mulliken_charges, mulliken_spin_densities) =
        compute_uhf_mulliken(molecule, basis, &p_alpha, &p_beta, &one_e.overlap)?;

    let nuc = molecule.nuclear_dipole_au();
    let ex = p_total.frobenius_dot(&one_e.dipole_x)?;
    let ey = p_total.frobenius_dot(&one_e.dipole_y)?;
    let ez = p_total.frobenius_dot(&one_e.dipole_z)?;
    let dipole_au = [nuc[0] - ex, nuc[1] - ey, nuc[2] - ez];
    let dipole_debye =
        (dipole_au[0].powi(2) + dipole_au[1].powi(2) + dipole_au[2].powi(2)).sqrt() * AU_TO_DEBYE;

    Ok(UhfResult {
        spin_kind: SpinKind::Unrestricted,
        n_electrons: n_elec,
        n_alpha,
        n_beta,
        n_basis,
        n_independent: n_indep,
        nuclear_repulsion_ha: e_nn,
        electronic_energy_ha: final_elec_energy,
        total_energy_ha: final_elec_energy + e_nn,
        kinetic_energy_ha,
        s_squared_exact,
        s_squared_expectation,
        converged,
        cycles,
        alpha_orbital_energies_ha: eps_alpha,
        beta_orbital_energies_ha: eps_beta,
        alpha_mo_coefficients: matrix_to_row_major(&c_alpha),
        beta_mo_coefficients: matrix_to_row_major(&c_beta),
        alpha_density_matrix: matrix_to_row_major(&p_alpha),
        beta_density_matrix: matrix_to_row_major(&p_beta),
        mulliken_charges,
        mulliken_spin_densities,
        dipole_au,
        dipole_debye,
    })
}

#[allow(clippy::too_many_arguments)]
fn build_initial_uhf_densities(
    molecule: &Molecule,
    basis: &BasisSet,
    one_e: &OneElectronIntegrals,
    x: &Matrix64,
    n_alpha: usize,
    n_beta: usize,
    config: &UhfConfig,
    backend: &dyn ComputeBackend,
) -> Result<(Matrix64, Matrix64)> {
    let n_elec = n_alpha + n_beta;
    match config.guess {
        InitialGuess::Sad if !config.mix_homo_lumo => {
            let p_sad = build_sad_density(molecule, basis, backend)?;
            let frac_a = (n_alpha as f64) / (n_elec as f64);
            let frac_b = (n_beta as f64) / (n_elec as f64);
            Ok((scale_matrix(&p_sad, frac_a), scale_matrix(&p_sad, frac_b)))
        }
        _ => {
            let (_eps, mut ca) = solve_fock(&one_e.core_hamiltonian, x, backend)?;
            let mut cb = ca.clone();
            if config.mix_homo_lumo && n_alpha > 0 && n_alpha < ca.ncols() {
                // 45-degree rotation of HOMO and LUMO breaks alpha/beta spatial symmetry
                let c = std::f64::consts::FRAC_1_SQRT_2;
                let h = n_alpha - 1;
                let l = n_alpha;
                for r in 0..ca.nrows() {
                    let vh = ca.get(r, h);
                    let vl = ca.get(r, l);
                    ca.set(r, h, c * (vh + vl));
                    cb.set(r, h, c * (vh - vl));
                }
            }
            Ok((
                build_spin_density(&ca, n_alpha, backend)?,
                build_spin_density(&cb, n_beta, backend)?,
            ))
        }
    }
}

fn solve_fock(
    fock: &Matrix64,
    x: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Matrix64)> {
    let f_orth = backend.matmul(&x.transpose(), fock)?.matmul(x)?;
    let eig = backend.symmetric_eigh(&f_orth)?;
    let c = backend.matmul(x, &eig.eigenvectors)?;
    Ok((eig.eigenvalues, c))
}

pub(crate) fn build_spin_density(
    mo_coeffs: &Matrix64,
    n_occ: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let n_b = mo_coeffs.nrows();
    if n_occ == 0 {
        return Ok(Matrix64::zeros(n_b, n_b));
    }
    let mut c_occ = Matrix64::zeros(n_b, n_occ);
    for r in 0..n_b {
        for c in 0..n_occ {
            c_occ.set(r, c, mo_coeffs.get(r, c));
        }
    }
    backend.matmul(&c_occ, &c_occ.transpose())
}

fn build_uhf_fock(h_core: &Matrix64, j_tot: &Matrix64, k_spin: &Matrix64) -> Matrix64 {
    let n = h_core.nrows();
    let mut f = Matrix64::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            f.set(r, c, h_core.get(r, c) + j_tot.get(r, c) - k_spin.get(r, c));
        }
    }
    f
}

fn diis_commutator(
    fock: &Matrix64,
    density: &Matrix64,
    overlap: &Matrix64,
    x: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let fps = backend.matmul(fock, density)?.matmul(overlap)?;
    let spf = fps.transpose();
    let err_ao = sub_matrices(&fps, &spf);
    backend.matmul(&x.transpose(), &err_ao)?.matmul(x)
}

fn stack_vertical(top: &Matrix64, bot: &Matrix64) -> Matrix64 {
    let n = top.nrows();
    let m = top.ncols();
    let mut out = Matrix64::zeros(2 * n, m);
    for r in 0..n {
        for c in 0..m {
            out.set(r, c, top.get(r, c));
            out.set(n + r, c, bot.get(r, c));
        }
    }
    out
}

fn split_vertical(stacked: &Matrix64, n: usize) -> (Matrix64, Matrix64) {
    let m = stacked.ncols();
    let mut top = Matrix64::zeros(n, m);
    let mut bot = Matrix64::zeros(n, m);
    for r in 0..n {
        for c in 0..m {
            top.set(r, c, stacked.get(r, c));
            bot.set(r, c, stacked.get(n + r, c));
        }
    }
    (top, bot)
}

fn scale_matrix(a: &Matrix64, factor: f64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, factor * a.get(r, c));
        }
    }
    out
}

fn compute_uhf_mulliken(
    molecule: &Molecule,
    basis: &BasisSet,
    p_alpha: &Matrix64,
    p_beta: &Matrix64,
    overlap: &Matrix64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let ps_a = p_alpha.matmul(overlap)?;
    let ps_b = p_beta.matmul(overlap)?;
    let mut charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    let mut spins = vec![0.0; molecule.atoms.len()];
    for bf in &basis.functions {
        let na = ps_a.get(bf.index, bf.index);
        let nb = ps_b.get(bf.index, bf.index);
        charges[bf.atom_index] -= na + nb;
        spins[bf.atom_index] += na - nb;
    }
    Ok((charges, spins))
}
